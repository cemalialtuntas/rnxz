/* rnxz - lossless compression of GNSS observation files (RINEX 2, 3 and 4)
 *
 * Version 1.0.0
 * Author: Cemali Altuntas, Department of Geomatic Engineering, Yildiz Technical University, Istanbul, Türkiye
 *
 * Build:  gcc -O3 -march=native -o rnxz rnxz.c -lm        (clang works too; do not use -ffast-math)
 * Use:    rnxz c [-1|-2] in.rnx out.rnxz    compress; -1 fast (default), -2 strongest
 *         rnxz d in.rnxz out.rnx            decompress ("-" = standard input / output)
 *         rnxz b [-1|-2] files...           size, time and byte-for-byte round trip test in memory
 *
 * After compressing, the result is decompressed in memory and compared with the input byte by byte. If they
 * differ, nothing is written and the exit code is not 0. CRC-32C sums protect the stored and the restored data.
 *
 * How it works
 *   1. The text is parsed into integers; the few properties of its layout are stored once. Lines that cannot be
 *      regenerated exactly (damaged records, unusual blanks) are stored as text, so nothing is ever lost.
 *   2. The receiver clock is estimated in every epoch from the common part of the third differences of the phases.
 *      Clock steps (whole milliseconds in many receivers) and steps of single pseudoranges only move the histories.
 *   3. One reference phase per satellite carries the geometry. Other phases, pseudoranges and Doppler are predicted
 *      from it, with the ionospheric change taken from the phases of two frequencies.
 *   4. Recursive least squares filters predict what is left (multipath, smoothing, inter-signal correlation).
 *   5. Residuals are coded with a range coder. Their expected size follows from recent residuals, C/N0 and the
 *      neighboring signals. Coarser native steps (1/256 m, 0.25 dB-Hz, ...) are detected and used.
 *
 * The arithmetic uses only + - * / and sqrt in a fixed order, so all compilers and processors give the same bits.
 * The file format (version 2) is described in docs/FORMAT.md.
 */
#define RNXZ_VERSION "1.0.0"
#ifdef __FAST_MATH__
#error "compile without -ffast-math"
#endif
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
#if defined(__MINGW32__) && !defined(__USE_MINGW_ANSI_STDIO)
#define __USE_MINGW_ANSI_STDIO 1
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
typedef int64_t i64;
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint16_t u16;
typedef uint8_t u8;
#define NSYS  7
#define MSIG  48
#define MPRN  100
#define NSATS (NSYS * MPRN)
#define CV    299792458.0
#define INL   static inline __attribute__((always_inline))
static const char SYSC[] = "GRECJIS";
INL double dabs(double x) { return x < 0 ? -x : x; }
INL i64 rnd(double x) { return x >= 0 ? (i64)(x + 0.5) : -(i64)(0.5 - x); }
/* deterministic math: only + - * / and bit operations */
INL double flog2(double x) {
  union {
    double d;
    u64 u;
  } v = {x};
  int e = (int)(v.u >> 52) - 1023;
  v.u = (v.u & 0xfffffffffffffULL) | 0x3ff0000000000000ULL;
  double m = v.d;
  if (m > 1.4142135623730951) {
    m *= 0.5;
    e++;
  }
  double y = (m - 1) / (m + 1), z = y * y;
  return e + y * (2.885390081777927 + z * (0.9617966939259757 + z * (0.5770780163555854 + z * 0.41219858311113)));
}
INL double fexp2(double x) {
  if (x < -60) x = -60;
  if (x > 60) x = 60;
  double f = x + (x >= 0 ? 0.5 : -0.5);
  int k = (int)f;
  double r = (x - k) * 0.6931471805599453;
  double p = 1 + r * (1 + r * (0.5 + r * (1.0 / 6 + r * (1.0 / 24 + r * (1.0 / 120 + r * (1.0 / 720))))));
  union {
    u64 u;
    double d;
  } v = {(u64)(k + 1023) << 52};
  return p * v.d;
}
/* fast table versions (about 0.2 % accurate, exact same bits everywhere) used for scales */
static double LGT[1025], EXT[257], RCP[512];
static char D3[1000][4];
static void tables(void) {
  if (RCP[1] != 0) return;
  for (int i = 0; i <= 1024; i++) LGT[i] = flog2(1 + (i + 0.5) / 1024.0);
  for (int i = 0; i <= 256; i++) EXT[i] = fexp2((i + 0.5) / 256.0);
  for (int i = 0; i < 1000; i++) {
    D3[i][0] = (char)('0' + i / 100);
    D3[i][1] = (char)('0' + i / 10 % 10);
    D3[i][2] = (char)('0' + i % 10);
    D3[i][3] = 0;
  }
  for (int i = 1; i < 512; i++) RCP[i] = 1.0 / i;
}
INL double tlog2(double x) {
  union {
    double d;
    u64 u;
  } v = {x};
  return (double)((int)(v.u >> 52) - 1023) + LGT[(v.u >> 42) & 1023];
}
INL double texp2(double x) {
  x += 1024;
  int k = (int)x;
  double f = x - k;
  union {
    u64 u;
    double d;
  } v = {(u64)(k - 1) << 52};
  return EXT[(int)(f * 256)] * v.d;
}
/* ---------- range coder ---------- */
typedef struct {
  int enc;
  u64 low;
  u32 range, code;
  u8 cache;
  u64 csz;
  u8 *b;
  size_t p, cap;
} RC;
static void rc_put(RC *r, int c) {
  if (r->p >= r->cap) {
    r->cap = r->cap * 2 + 65536;
    r->b = realloc(r->b, r->cap);
  }
  r->b[r->p++] = (u8)c;
}
static void rc_shift(RC *r) {
  if ((u32)r->low < 0xff000000u || (r->low >> 32)) {
    int cy = (int)(r->low >> 32);
    if (r->csz) {
      rc_put(r, r->cache + cy);
      while (--r->csz) rc_put(r, 0xff + cy);
    }
    r->cache = (u8)(r->low >> 24);
  }
  r->csz++;
  r->low = (r->low & 0x00ffffffu) << 8;
}
INL int rc_get(RC *r) { return r->p < r->cap ? r->b[r->p++] : (r->p++, 0); }
static void rc_ienc(RC *r) {
  memset(r, 0, sizeof *r);
  r->enc = 1;
  r->range = 0xffffffffu;
  r->csz = 0;
  r->cache = 0;
  r->csz = 1;
}
static void rc_idec(RC *r, const u8 *b, size_t n) {
  memset(r, 0, sizeof *r);
  r->range = 0xffffffffu;
  r->b = (u8 *)b;
  r->cap = n;
  for (int i = 0; i < 5; i++) r->code = (r->code << 8) | rc_get(r);
}
static void rc_flush(RC *r) {
  for (int i = 0; i < 5; i++) rc_shift(r);
}
INL void rc_norm(RC *r) {
  while (r->range < (1u << 24)) {
    if (r->enc) rc_shift(r);
    else r->code = (r->code << 8) | rc_get(r);
    r->range <<= 8;
  }
}
INL int rc_bit(RC *r, int bit, u32 p1, int sh) {
  u32 b = (r->range >> sh) * p1;
  if (r->enc) {
    if (bit) r->range = b;
    else {
      r->low += b;
      r->range -= b;
    }
  } else {
    bit = r->code < b;
    if (bit) r->range = b;
    else {
      r->code -= b;
      r->range -= b;
    }
  }
  rc_norm(r);
  return bit;
}
INL u32 rc_raw(RC *r, u32 v, int n) {
  u32 out = 0;
  while (n > 0) {
    int k = n > 12 ? 12 : n;
    n -= k;
    u32 t = r->range >> k;
    if (r->enc) {
      u32 c = (v >> n) & ((1u << k) - 1);
      r->low += (u64)t * c;
    } else {
      u32 c = r->code / t;
      if (c >> k) c = (1u << k) - 1;
      r->code -= t * c;
      out |= c << n;
    }
    r->range = t;
    rc_norm(r);
  }
  return r->enc ? v : out;
}
/* ---------- adaptive binary models for side information ---------- */
typedef struct {
  u16 p;
  u16 n;
} Bm;
INL int abit(RC *r, Bm *m, int bit) {
  if (!m->n) {
    m->p = 32768;
    m->n = 1;
  }
  u32 p = m->p;
  if (p < 40) p = 40;
  if (p > 65496) p = 65496;
  bit = rc_bit(r, bit, p, 16);
  int t = bit ? 65535 : 0;
  int k = m->n + 1;
  if (k < 90) m->n++;
  else k = 90;
  m->p += (t - (int)m->p) / k;
  return bit;
}
#define NBM 65536
static int asym(RC *r, Bm *tb, u32 ctx, int v, int nb) {
  int node = 1;
  for (int i = nb - 1; i >= 0; i--) {
    u32 h = (ctx * 2654435761u + node * 40503u * 65537u);
    h ^= h >> 15;
    node = node * 2 + abit(r, &tb[h & (NBM - 1)], (v >> i) & 1);
  }
  return node - (1 << nb);
}
/* same, but the probability is the count-weighted mean of two contexts */
static int asym2(RC *r, Bm *tb, u32 c1, u32 c2, int v, int nb) {
  int node = 1;
  for (int i = nb - 1; i >= 0; i--) {
    Bm *m[2];
    u32 c[2] = {c1, c2};
    double w = 0, p = 0;
    for (int k = 0; k < 2; k++) {
      u32 h = (c[k] * 2654435761u + (u32)node * 40503u * 65537u);
      h ^= h >> 15;
      m[k] = &tb[h & (NBM - 1)];
      if (!m[k]->n) {
        m[k]->p = 32768;
        m[k]->n = 1;
      }
      int n = m[k]->n;
      double q = (double)m[k]->p - 32768;
      double z = (q < 0 ? -q : q) * (1.0 / 32768) + 0.05;
      z *= n;
      w += z;
      p += z * m[k]->p;
    }
    u32 P = (u32)(p / w);
    if (P < 40) P = 40;
    if (P > 65496) P = 65496;
    int b = rc_bit(r, (v >> i) & 1, P, 16);
    for (int k = 0; k < 2; k++) {
      int n = m[k]->n + 1;
      if (n < 120) m[k]->n++;
      else n = 120;
      m[k]->p += ((b ? 65535 : 0) - (int)m[k]->p) / n;
    }
    node = node * 2 + b;
  }
  return node - (1 << nb);
}
static i64 aint(RC *r, Bm *tb, u32 ctx, i64 v) {
  u64 a = v < 0 ? 0 - (u64)v : (u64)v;
  int e = 0;
  if (r->enc)
    while (e < 63 && (a >> e)) e++;
  e = asym(r, tb, ctx * 4 + 1, e, 6);
  if (!e) return 0;
  int s = asym(r, tb, ctx * 4 + 2 + (e < 4 ? e * 977 : 0), v < 0, 1);
  u64 o = 1;
  for (int i = e - 2, k = 0; i >= 0; i--, k++) {
    int b = (int)(a >> i) & 1;
    if (k < 2) b = asym(r, tb, ctx * 4 + 3 + e * 7919 + (u32)(o & 7) * 131 + k * 17, b, 1);
    else b = (int)rc_raw(r, b, 1);
    o = o * 2 + b;
  }
  return s ? -(i64)o : (i64)o;
}
/* The decoder does not trust the numbers in the file: any number that the encoder cannot have written ends the
 * program. */
static void damaged(void) {
  fprintf(stderr, "rnxz: file is damaged\n");
  exit(2);
}
INL i64 lim(i64 v, i64 lo, i64 hi) {
  if (v < lo || v > hi) damaged();
  return v;
}
INL i64 wadd(i64 a, i64 b) { return (i64)((u64)a + (u64)b); } /* these two wrap instead of overflowing */
INL i64 wsub(i64 a, i64 b) { return (i64)((u64)a - (u64)b); }
INL void rc_over(const RC *r) {
  if (!r->enc && r->p > r->cap + 16) damaged();
}
/* ---------- small context-mixing model for header text ---------- */
typedef struct {
  u16 *t;
  double w[256][5];
} Txt;
static int txbyte(RC *r, Txt *T, int c, const u32 *h, int code) {
  int node = 1;
  for (int i = 7; i >= 0; i--) {
    u16 *s[5];
    double x[5], dot = 0;
    double *w = T->w[node];
    for (int k = 0; k < 5; k++) {
      u32 q = (h[k] + node * 0x9E3779B1u) * 0x85EBCA6Bu;
      q ^= q >> 13;
      s[k] = &T->t[(k << 18) + (q & 0x3ffff)];
      double p = (*s[k] + 0.5) / 65536;
      x[k] = flog2(p / (1 - p));
      dot += w[k] * x[k];
    }
    double p = 1 / (1 + fexp2(-dot));
    u32 q = (u32)(p * 65536);
    if (q < 32) q = 32;
    if (q > 65504) q = 65504;
    int b = (c >> i) & 1;
    if (code) { b = rc_bit(r, b, q, 16); }
    double e = (b - p) * 0.02;
    for (int k = 0; k < 5; k++) {
      w[k] += e * x[k];
      *s[k] += ((b ? 65535 : 0) - (int)*s[k]) / (k < 2 ? 10 : 4);
    }
    node = node * 2 + b;
  }
  return node & 255;
}
static void txcode(RC *r, Txt *T, char *s, int n, int code) {
  int c1 = 0, c2 = 0, c3 = 0, c4 = 0, col = 0;
  u8 up[256] = {0};
  for (int i = 0; i < n; i++) {
    u32 h[5] = {(u32)c1 * 7u + 1, ((u32)c1 | c2 << 8) * 31u + 2, ((u32)c1 | c2 << 8 | c3 << 16) * 0x2545F491u + 3,
                ((u32)c1 | c2 << 8 | c3 << 16 | (u32)c4 << 24) * 0x9E3779B1u + 4,
                ((u32)(col << 8) | up[col]) * 0x1000193u + (u32)c1 * 0x3D4D51CBu};
    int c = txbyte(r, T, (u8)s[i], h, code);
    if (code) s[i] = (char)c;
    up[col] = (u8)c;
    col = c == '\n' ? 0 : col < 255 ? col + 1 : 255;
    c4 = c3;
    c3 = c2;
    c2 = c1;
    c1 = c;
  }
}
#define PCAP 1e6
/* ---------- recursive least squares ----------
 * plain loops with a fixed order of operations, so every compiler and vector width gives the same bits */
#define NT 12
typedef struct {
  double d[NT] __attribute__((aligned(32)));
} Vt;
typedef struct {
  double w[NT] __attribute__((aligned(32)));
  double il;
  int n, cnt;
  double P[NT * NT] __attribute__((aligned(32)));
} Rls; /* P has stride n */
static void rls_init(Rls *r, int n, double lam, double p0, const Rls *w0) {
  memset(r, 0, sizeof *r);
  r->n = n;
  r->il = 1 / lam;
  if (w0 && w0->cnt) {
    memcpy(r->w, w0->w, sizeof r->w);
    p0 *= 0.3;
  }
  for (int i = 0; i < n; i++) r->P[i * n + i] = p0;
}
INL double vdot(const double *restrict a, const double *restrict b, int n) {
  double s[4] = {0, 0, 0, 0};
  for (int i = 0; i < n; i += 4)
    for (int l = 0; l < 4; l++) s[l] += a[i + l] * b[i + l];
  return (s[0] + s[1]) + (s[2] + s[3]);
}
INL double pred_n(const Rls *r, const Vt *f, int n) { return vdot(r->w, f->d, n); }
INL void upd_n(Rls *restrict r, const Vt *restrict f, double err, int n) {
  double k[NT] __attribute__((aligned(32)));
  for (int i = 0; i < n; i++) k[i] = r->P[i] * f->d[0];
  for (int j = 1; j < n; j++) {
    double q = f->d[j];
    for (int i = 0; i < n; i++) k[i] += r->P[j * n + i] * q;
  }
  double h = vdot(k, f->d, n);
  if (!(h >= 0 && h < 1e12 && err < 1e12 && err > -1e12)) {
    memset(r->P, 0, sizeof r->P);
    memset(r->w, 0, sizeof r->w);
    for (int j = 0; j < n; j++) r->P[j * n + j] = 0.1;
    return;
  } /* numerical safeguard */
  double il = r->il, g = 1 / (1 / il + h), ge = g * err, sg = __builtin_sqrt(g);
  for (int i = 0; i < n; i++) r->w[i] += k[i] * ge;
  for (int i = 0; i < n; i++) k[i] *= sg; /* P stays exactly symmetric */
  for (int j = 0; j < n; j++) {
    double q = k[j];
    double *restrict p = r->P + j * n;
    for (int i = 0; i < n; i++) p[i] = (p[i] - k[i] * q) * il;
  }
  if ((++r->cnt & 31) == 0)
    for (int j = 0; j < n; j++)
      if (r->P[j * n + j] > PCAP) {
        for (int i = 0; i < n; i++) r->P[j * n + i] = r->P[i * n + j] = 0;
        r->P[j * n + j] = 1;
      }
} /* inputs that stay zero must not blow up */
INL double rls_pred(const Rls *r, const Vt *f) { return r->n == 8 ? pred_n(r, f, 8) : pred_n(r, f, 12); }
INL void rls_upd(Rls *r, const Vt *f, double err) {
  if (r->n == 8) upd_n(r, f, err, 8);
  else upd_n(r, f, err, 12);
}
/* ---------- value coder: scale-normalized symbols with semi-static tables ---------- */
#define NSY 64
typedef struct {
  u32 h[NSY];
  u16 c[NSY + 1];
  u8 q[64];
  u32 tot, left, step;
  int init;
} Tab;
static void tab_build(Tab *t) {
  u32 s = 0;
  double k = (32768.0 - NSY) / t->tot;
  t->c[0] = 0;
  for (int i = 0; i < NSY; i++) {
    s += t->h[i];
    t->c[i + 1] = (u16)((u32)(s * k) + i + 1);
  }
  t->c[NSY] = 32768;
  int j = 0;
  for (int i = 0; i < 64; i++) {
    while (t->c[j + 1] <= i * 512) j++;
    t->q[i] = (u8)j;
  }
}
static void
tab_init(Tab *t, double s,
         double off) { /* prior: mixture of Laplace-like and Gaussian-like shapes with mean absolute value s */
  double w = 0, p[NSY];
  for (int i = 0; i < NSY - 1; i++) {
    double a = dabs(i - 31 - off) / s;
    p[i] = 0.55 * fexp2(-a * a * 0.4592) + 0.3 * fexp2(-a * 1.4427) + 0.004 / (1 + a * a);
    w += p[i];
  }
  p[NSY - 1] = w * 0.002;
  w *= 1.002;
  for (int i = 0; i < NSY; i++) t->h[i] = 1 + (u32)(p[i] / w * 1024 * 1.0);
  t->tot = 0;
  for (int i = 0; i < NSY; i++) t->tot += t->h[i];
  t->left = t->step = 12;
  t->init = 1;
  tab_build(t);
}
INL int tab_code(RC *r, Tab *t, int y) {
  u32 tt = r->range >> 15;
  if (!r->enc) {
    u32 v = r->code / tt;
    if (v > 32767) v = 32767;
    y = t->q[v >> 9];
    while (t->c[y + 1] <= v) y++;
    r->code -= tt * t->c[y];
  } else r->low += (u64)tt * t->c[y];
  r->range = tt * (t->c[y + 1] - t->c[y]);
  rc_norm(r);
  t->h[y] += 32;
  t->tot += 32;
  if (--t->left == 0) {
    if (t->step < 1024) t->step *= 2;
    if (t->tot > 32 * 60000) {
      t->tot = 0;
      for (int i = 0; i < NSY; i++) {
        t->h[i] = (t->h[i] >> 1) + 1;
        t->tot += t->h[i];
      }
    }
    t->left = t->step;
    tab_build(t);
  }
  return y;
}
/* ---------- parsed file ---------- */
typedef struct {
  i64 t, clk;
  int flag, ns, hasclk, r0, txt0, txtn, pico; /* pico: picoseconds of RINEX 4.02 plus 1, 0 = none */
} Ep;
#define EV(f) (((f) > 1 && (f) < 6) || (f) == 8) /* records without satellites: events and lines kept as text */
#define HX    9
#define NXP   3
typedef struct {
  Rls r;
  Rls *rx;
  double er, p[3], ev[3];
  double x[HX];
  double q[6];
  double rs[6];
  double s1, s2, s3;
  double fast, slow, lastz;
  double dev, e1, e2, wv, d1, pf;
  int ke, n, ns, rol, sid;
  u32 hp;
  u8 li, ss, zh;
} Ch;
typedef struct {
  double v;
  int n;
} Cell;
typedef struct {
  double a, n;
} Stk;
typedef struct {
  double rate, dI;
  u8 pf, ff;
} Sst;
typedef struct {
  RC rc;
  int level, enc, ver;
  const char *in;
  size_t nin;
  char *hdr;
  int nh;
  int nsig[NSYS];
  char sig[NSYS][MSIG][4];
  int slot[MPRN];
  u32 sty;
#define SPICO 256
  Ep *E;
  int nE, cE;
  u16 *rs;
  u32 *ro;
  int nR, cR;
  i64 *V;
  u8 *PR, *LI, *SI;
  size_t nV, cV;
  char *txt;
  int ntx, ctx;
  int gm[NSYS][MSIG];
  int16_t gidx[NSYS][MSIG][1000], gval[NSYS][MSIG][1000];
  u8 gmask[NSYS][MSIG][1000];
  int dsg[NSYS][MSIG];
  Bm *bm;
  Tab *tab;
  Ch *C[NSATS];
  u8 fmp[NSYS][MSIG], fhd[NSYS][MSIG];
  int fcnt[NSYS];
  Rls (*sw)[NSYS][MSIG]; /* starting weights per role and signal */
  Cell tc[6][NSYS][MSIG][64];
  Cell ts[6][NSYS][MSIG];
  double gw[12][4];
  Cell st0[6][5];
  Stk sk[5][NSYS * MSIG];
  Sst ss[NSATS];
  u8 ssm[NSYS][MSIG][256];
  float hm[NSYS][MSIG], hl[NSYS][MSIG], ht[NSYS][MSIG], hi[NSYS][MSIG];
  signed char tw[NSYS][MSIG];
  int ord[NSYS][4][MSIG], no[NSYS][4], smap[NSYS][MSIG];
  double lam[NSATS][10];
  double mr; /* satellite without phase and Doppler: largest believable range change per epoch, else 0 */
  double jc; /* clock step of the pseudoranges in this epoch that the phases do not have */
  char *O;
  size_t on, oc;
} Gz;
static void bad(Gz *g, const char *m) {
  (void)g;
  fprintf(stderr, "rnxz: %s\n", m);
  exit(2);
}
INL int sysi(char c) {
  switch (c) {
  case 'G':
    return 0;
  case 'R':
    return 1;
  case 'E':
    return 2;
  case 'C':
    return 3;
  case 'J':
    return 4;
  case 'I':
    return 5;
  case 'S':
    return 6;
  }
  return -1;
}
static i64 days(int y, int m, int d) {
  y -= m <= 2;
  int era = y / 400;
  int yoe = y - era * 400, doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1,
      doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return (i64)era * 146097 + doe;
}
static void civ(i64 z, int *y, int *m, int *d) {
  int era = (int)(z / 146097), doe = (int)(z - (i64)era * 146097);
  int yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  int doy = doe - (365 * yoe + yoe / 4 - yoe / 100), mp = (5 * doy + 2) / 153;
  *d = doy - (153 * mp + 2) / 5 + 1;
  *m = mp < 10 ? mp + 3 : mp - 9;
  *y = yoe + era * 400 + (*m <= 2);
}
static i64 pnum(const char *s, int len, int dec, int *ok) {
  i64 v = 0;
  int neg = 0, seen = 0, dp = -1, big = 0;
  for (int i = 0; i < len; i++) {
    char c = s[i];
    if (c == '-') neg = 1;
    else if (c == '.') dp = 0;
    else if (c >= '0' && c <= '9') {
      if (v >= 100000000000000000) big = 1;
      else if (dp < dec) {
        v = v * 10 + (c - '0');
        if (dp >= 0) dp++;
      }
      seen = 1;
    }
  }
  *ok = seen;
  if (dp < 0) dp = 0;
  while (dp < dec) {
    if (v >= 100000000000000000) big = 1; /* absurd number: the line is kept as text */
    else v *= 10;
    dp++;
  }
  if (big) return *ok = 0;
  return neg ? -v : v;
}
static int fint(const char *s, int n) {
  int v = 0;
  for (int i = 0; i < n; i++)
    if (s[i] >= '0' && s[i] <= '9') v = v * 10 + s[i] - '0';
  return v;
}
/* 14 character field, normal layout "ddddddddd.ddd" */
INL i64 fval(const char *p, int *ok) {
  u64 x;
  memcpy(&x, p + 2, 8);
  x |= 0x1010101010101010ull; /* blank becomes '0' */
  if (p[10] == '.' && p[0] == ' ' && p[1] == ' ' && p[9] != ' ' &&
      ((x & 0xf0f0f0f0f0f0f0f0ull) | (((x + 0x0606060606060606ull) & 0xf0f0f0f0f0f0f0f0ull) >> 4)) ==
          0x3333333333333333ull) {
    unsigned a = (u8)p[11] - '0', b = (u8)p[12] - '0', c = (u8)p[13] - '0';
    if (a < 10 && b < 10 && c < 10) {
      x -= 0x3030303030303030ull;
      x = x * 10 + (x >> 8);
      x = (((x & 0x000000ff000000ffull) * 0x000f424000000064ull) +
           (((x >> 16) & 0x000000ff000000ffull) * 0x0000271000000001ull)) >>
          32;
      *ok = 1;
      return (i64)((x & 0xffffffffull) * 1000 + a * 100 + b * 10 + c);
    }
  }
  if (p[10] == '.') {
    u64 v = 0;
    int neg = 0, i = 0;
    while (i < 10 && p[i] == ' ') i++;
    if (i < 10 && p[i] == '-') {
      neg = 1;
      i++;
    }
    for (; i < 10; i++) {
      unsigned c = (u8)p[i] - '0';
      if (c > 9) goto slow;
      v = v * 10 + c;
    }
    unsigned a = (u8)p[11] - '0', b = (u8)p[12] - '0', c = (u8)p[13] - '0';
    if (a > 9 || b > 9 || c > 9) goto slow;
    v = v * 1000 + a * 100 + b * 10 + c;
    *ok = 1;
    return neg ? -(i64)v : (i64)v;
  }
slow:
  return pnum(p, 14, 3, ok);
}
static void header(Gz *g) {
  char *p = g->hdr, *e = p + g->nh;
  int cs = -1, k = 0, first = 1, fs = 0;
  g->ver = 0;
  while (p < e) {
    char *q = memchr(p, '\n', e - p);
    if (!q) q = e;
    int L = (int)(q - p);
    char ln[128];
    memset(ln, ' ', 127);
    ln[127] = 0;
    memcpy(ln, p, L < 127 ? L : 127);
    if (first) {
      g->ver = ln[5] - '0';
      if (ln[20] != 'O' || g->ver < 2 || g->ver > 4) bad(g, "not a RINEX 2, 3 or 4 observation file");
      fs = sysi(ln[40]);
      first = 0;
    }
    if (!memcmp(ln + 60, "SYS / # / OBS TYPES", 19) && g->ver > 2) {
      if (ln[0] != ' ') {
        cs = sysi(ln[0]);
        if (cs < 0) bad(g, "unknown satellite system");
        k = 0;
        g->nsig[cs] = fint(ln + 3, 3);
        if (g->nsig[cs] > MSIG) bad(g, "too many observation types");
      }
      if (cs >= 0)
        for (int i = 0; i < 13 && k < g->nsig[cs]; i++, k++) memcpy(g->sig[cs][k], ln + 7 + 4 * i, 3);
    }
    if (!memcmp(ln + 60, "# / TYPES OF OBSERV", 19) && g->ver == 2) {
      int n = fint(ln, 6);
      if (n) {
        k = 0;
        if (n > MSIG) bad(g, "too many observation types");
        for (int s = 0; s < NSYS; s++) g->nsig[s] = n;
      }
      for (int i = 0; i < 9 && k < g->nsig[0]; i++, k++)
        for (int s = 0; s < NSYS; s++) {
          char *z = g->sig[s][k];
          z[0] = ln[10 + 6 * i];
          z[1] = ln[11 + 6 * i];
          z[2] = ' ';
          if (z[0] == 'P') {
            z[0] = 'C';
            z[2] = 'P';
          }
        }
    }
    if (!memcmp(ln + 60, "GLONASS SLOT / FRQ #", 20))
      for (int i = 0; i < 8; i++)
        if (ln[4 + 7 * i] == 'R') {
          int s = fint(ln + 5 + 7 * i, 2), f = fint(ln + 8 + 7 * i, 2);
          g->slot[s] = ln[8 + 7 * i] == '-' ? -f : f;
        }
    p = q + 1;
  }
  (void)fs;
  static const char ty[] = "SLCD";
  memset(g->no, 0, sizeof g->no);
  for (int s = 0; s < NSYS; s++)
    for (int t = 0; t < 4; t++)
      for (int j = 0; j < g->nsig[s]; j++) {
        char c = g->sig[s][j][0]; /* other types (channel numbers X, ionosphere I) are handled like signal strength */
        if (c == ty[t] || (t == 0 && c != 'L' && c != 'C' && c != 'D')) g->ord[s][t][g->no[s][t]++] = j;
      }
  for (int s = 0; s < NSYS; s++)
    for (int j = 0; j < g->nsig[s]; j++) {
      g->smap[s][j] = -1;
      for (int k = 0; k < g->nsig[s]; k++)
        if (g->sig[s][k][0] == 'S' && g->sig[s][k][1] == g->sig[s][j][1]) {
          if (g->sig[s][k][2] == g->sig[s][j][2]) {
            g->smap[s][j] = k;
            break;
          }
          if (g->ver == 2) g->smap[s][j] = k;
        }
    }
  for (int s = 0; s < NSYS; s++)
    for (int j = 0; j < g->nsig[s]; j++) {
      g->tw[s][j] = -1;
      for (int k = 0; k < j; k++)
        if (g->sig[s][k][1] == g->sig[s][j][1] && (g->sig[s][k][2] == g->sig[s][j][2] || g->ver == 2)) {
          g->tw[s][j] = (signed char)k;
          break;
        }
    }
  for (int s = 0; s < NSYS; s++)
    for (int n = 0; n < MPRN; n++)
      for (int b = 0; b < 10; b++) {
        double f = 0;
        switch (SYSC[s]) {
        case 'G':
        case 'J':
        case 'S':
          f = b == 1 ? 1575.42 : b == 2 ? 1227.60 : b == 5 ? 1176.45 : b == 6 ? 1278.75 : 0;
          break;
        case 'R':
          f = b == 1   ? 1602 + g->slot[n] * 0.5625
              : b == 2 ? 1246 + g->slot[n] * 0.4375
              : b == 3 ? 1202.025
              : b == 4 ? 1600.995
              : b == 6 ? 1248.06
                       : 0;
          break;
        case 'E':
          f = b == 1 ? 1575.42 : b == 5 ? 1176.45 : b == 7 ? 1207.14 : b == 8 ? 1191.795 : b == 6 ? 1278.75 : 0;
          break;
        case 'C':
          f = b == 2   ? 1561.098
              : b == 1 ? 1575.42
              : b == 5 ? 1176.45
              : b == 7 ? 1207.14
              : b == 8 ? 1191.795
              : b == 6 ? 1268.52
                       : 0;
          break;
        case 'I':
          f = b == 5 ? 1176.45 : b == 9 ? 2492.028 : b == 1 ? 1575.42 : 0;
          break;
        }
        if (f == 0) f = 1500;
        g->lam[s * MPRN + n][b] = CV / (f * 1e6);
      }
}
static void grow_rec(Gz *g, int nv) {
  if (g->nR + 1 >= g->cR) {
    g->cR = g->cR * 2 + 8192;
    g->rs = realloc(g->rs, g->cR * sizeof(u16));
    g->ro = realloc(g->ro, g->cR * sizeof(u32));
  }
  if (g->nV + nv >= g->cV) {
    g->cV = (g->nV + nv) * 2 + 65536;
    g->V = realloc(g->V, g->cV * sizeof(i64));
    g->PR = realloc(g->PR, g->cV);
    g->LI = realloc(g->LI, g->cV);
    g->SI = realloc(g->SI, g->cV);
  }
}
static Ep *add_ep(Gz *g) {
  if (g->nE >= g->cE) {
    g->cE = g->cE * 2 + 1024;
    g->E = realloc(g->E, g->cE * sizeof(Ep));
  }
  memset(&g->E[g->nE], 0, sizeof(Ep));
  return &g->E[g->nE++];
}
INL void putrec(Gz *g, int sat) {
  int n = g->nsig[sat / MPRN];
  grow_rec(g, n);
  g->rs[g->nR] = (u16)sat;
  g->ro[g->nR++] = (u32)g->nV;
  memset(g->V + g->nV, 0, n * 8);
  memset(g->PR + g->nV, 0, n);
  memset(g->LI + g->nV, 0, n);
  memset(g->SI + g->nV, 0, n);
  g->nV += n;
}
INL void field(Gz *g, size_t at, const char *p, int av) {
  char t[16];
  if (av < 16) {
    memset(t, ' ', 16);
    if (av > 0) memcpy(t, p, av);
    p = t;
  }
  int ok;
  i64 v = fval(p, &ok);
  g->V[at] = v;
  g->PR[at] = ok ? (v ? 1 : 2) : 0;
  unsigned a = (u8)p[14] - '0', b = (u8)p[15] - '0';
  g->LI[at] = a <= 9 ? a + 1 : 0;
  g->SI[at] = b <= 9 ? b + 1 : 0;
}
static int satid(const char *p) {
  int s = p[0] == ' ' ? 0 : sysi(p[0]);
  if (s < 0) return -1;
  int a = p[1] >= '0' && p[1] <= '9' ? p[1] - '0' : 0, b = p[2] >= '0' && p[2] <= '9' ? p[2] - '0' : 0;
  return s * MPRN + a * 10 + b;
}
static void addtxt(Gz *g, const char *p, int l) {
  if (g->ntx + l >= g->ctx) {
    g->ctx = (g->ntx + l) * 2 + 1000;
    g->txt = realloc(g->txt, g->ctx);
  }
  memcpy(g->txt + g->ntx, p, l);
  g->ntx += l;
}
static void parse(Gz *g) {
  const char *p = g->in + g->nh, *e = g->in + g->nin, *q;
#define NEXT                                                                                                           \
  {                                                                                                                    \
    q = memchr(p, '\n', e - p);                                                                                        \
    if (!q) q = e;                                                                                                     \
    L = (int)(q - p);                                                                                                  \
    if (L && p[L - 1] == '\r') L--;                                                                                    \
  }
  int L;
  while (p < e) {
    NEXT;
    char ln[84];
    memset(ln, ' ', 83);
    ln[83] = 0;
    memcpy(ln, p, L < 83 ? L : 83);
    Ep *ep = add_ep(g);
    int ok;
    ep->r0 = g->nR;
    ep->t = -1;
    if (g->ver > 2) {
      if (p[0] != '>' || ln[31] < '0' || ln[31] > '6') {
      junk:
        ep->flag = 8;
        ep->txt0 = g->ntx;
        addtxt(g, p, (int)(q - p));
        addtxt(g, "\n", 1);
        ep->txtn = g->ntx - ep->txt0;
        p = q + 1;
        continue;
      }
      int y = fint(ln + 2, 4), m = fint(ln + 7, 2), d = fint(ln + 10, 2);
      i64 s = pnum(ln + 18, 11, 7, &ok);
      if (ok && y && m)
        ep->t = (days(y, m, d) * 86400 + fint(ln + 13, 2) * 3600 + fint(ln + 16, 2) * 60) * 10000000LL + s;
      ep->flag = ln[31] == ' ' ? 0 : ln[31] - '0';
      ep->ns = fint(ln + 32, 3);
      ep->clk = pnum(ln + 41, 15, 12, &ok);
      ep->hasclk = ok;
      int v = L >= 62 && ln[56] == ' ' ? 1 : 0;
      for (int i = 57, w = 10000; i < 62 && v; i++, w /= 10) v = ln[i] < '0' || ln[i] > '9' ? 0 : v + (ln[i] - '0') * w;
      if ((ep->pico = v)) g->sty = SPICO;
    } else {
      if ((ln[28] != ' ' && (ln[28] < '0' || ln[28] > '6')) || ln[0] != ' ' || (ln[3] != ' ' || ln[6] != ' ') ||
          ((ln[28] == ' ' || ln[28] < '2') && ln[18] != '.'))
        goto junk;
      int y = fint(ln + 1, 2), m = fint(ln + 4, 2), d = fint(ln + 7, 2);
      i64 s = pnum(ln + 15, 11, 7, &ok);
      if (ok && m)
        ep->t = (days(y < 80 ? 2000 + y : 1900 + y, m, d) * 86400 + fint(ln + 10, 2) * 3600 + fint(ln + 13, 2) * 60) *
                    10000000LL +
                s;
      ep->flag = ln[28] == ' ' ? 0 : ln[28] - '0';
      ep->ns = fint(ln + 29, 3);
      ep->clk = L > 68 ? pnum(ln + 68, 12, 9, &ok) : (ok = 0, 0);
      ep->hasclk = ok;
    }
    if (ep->ns > 250 && !(ep->flag > 1 && ep->flag < 6)) goto junk;
    if (ep->flag > 1 && ep->flag < 6) {
      p = q + 1;
      ep->txt0 = g->ntx;
      for (int i = 0; i < ep->ns && p < e; i++) {
        NEXT;
        int l = (int)(q - p) + (q < e);
        addtxt(g, p, l);
        if (q >= e) addtxt(g, "\n", 1);
        p = q + 1;
      }
      ep->txtn = g->ntx - ep->txt0;
      continue;
    }
    if (g->ver > 2) {
      p = q + 1;
      for (int i = 0; i < ep->ns; i++) {
        if (p >= e || p[0] == '>') {
          ep->ns = i;
          break;
        }
        NEXT;
        int id = L < 3 ? -1 : satid(p);
        if (id < 0) {
          ep->ns = i;
          break;
        }
        putrec(g, id);
        size_t b = g->ro[g->nR - 1];
        int n = g->nsig[id / MPRN];
        for (int j = 0; j < n; j++) {
          int o = 3 + 16 * j;
          if (o >= L) break;
          field(g, b + j, p + o, L - o);
        }
        p = q + 1;
      }
    } else {
      int id[256];
      for (int i = 0; i < ep->ns; i++) {
        if (i && i % 12 == 0) {
          p = q + 1;
          if (p >= e) {
            ep->ns = i;
            break;
          }
          NEXT;
          memset(ln, ' ', 83);
          memcpy(ln, p, L < 83 ? L : 83);
        }
        id[i] = satid(ln + 32 + 3 * (i % 12));
        if (id[i] < 0) {
          if (i < 12) {
            ep->ns = 0;
            goto junk;
          }
          ep->ns = i;
          break;
        }
      }
      p = q + 1;
      for (int i = 0; i < ep->ns; i++) {
        putrec(g, id[i]);
        size_t b = g->ro[g->nR - 1];
        int n = g->nsig[0];
        for (int j = 0; j < n; j += 5) {
          if (p >= e) break;
          NEXT;
          for (int k = 0; k < 5 && j + k < n; k++) {
            int o = 16 * k;
            if (o >= L) break;
            field(g, b + j + k, p + o, L - o);
          }
          p = q + 1;
        }
      }
    }
  }
}
/* ---------- text output ---------- */
INL char *d2(char *o, int v, int sp) {
  o[0] = v < 10 && sp ? ' ' : '0' + v / 10 % 10;
  o[1] = '0' + v % 10;
  return o + 2;
}
INL char *dn(char *o, u64 v, int w) {
  for (int i = w - 1; i >= 0; i--) {
    o[i] = '0' + (char)(v % 10);
    v /= 10;
  }
  return o + w;
}
INL void outval(char *o, i64 v, u32 sty) {
  u64 a = v < 0 ? -(u64)v : (u64)v;
  u32 f = (u32)(a % 1000);
  a /= 1000;
  memset(o, ' ', 10);
  o[10] = '.';
  memcpy(o + 11, D3[f], 3);
  if (a >= 10000000000ull) a %= 10000000000ull;
  int i = 9;
  if (!a) {
    if (!(v < 0 ? sty & 2 : sty & 4)) o[i--] = '0';
  } else {
    u32 b = (u32)(a % 1000000000ull), h = (u32)(a / 1000000000ull);
    if (h || b >= 1000000) {
      memcpy(o + 7, D3[b % 1000], 3);
      b /= 1000;
      memcpy(o + 4, D3[b % 1000], 3);
      b /= 1000;
      memcpy(o + 1, D3[b], 3);
      if (h) {
        o[0] = (char)('0' + h);
        i = -1;
      } else {
        i = 0;
        while (o[i + 1] == '0') o[++i] = ' ';
      }
    } else if (b >= 1000) {
      memcpy(o + 7, D3[b % 1000], 3);
      memcpy(o + 4, D3[b / 1000], 3);
      i = 3;
      while (o[i + 1] == '0') o[++i] = ' ';
    } else {
      memcpy(o + 7, D3[b], 3);
      i = 6;
      while (o[i + 1] == '0') o[++i] = ' ';
    }
  }
  if (v < 0 && i >= 0) o[i] = '-';
}
static void emit(Gz *g, int maxe) {
  u32 st = g->sty;
  g->on = 0;
  for (int i = 0; i < g->nE && i < maxe; i++) {
    Ep *ep = &g->E[i];
    size_t need = g->on + (size_t)(ep->ns + 2) * (16 * MSIG + 40) + ep->txtn + 400;
    if (need > g->oc) {
      g->oc = need * 3 / 2 + (size_t)g->nV * 17;
      g->O = realloc(g->O, g->oc);
    }
    char *o = g->O + g->on;
    if (ep->flag == 8) {
      memcpy(o, g->txt + ep->txt0, ep->txtn);
      g->on += ep->txtn;
      continue;
    }
    int y = 0, m = 0, d = 0, r = 0;
    u64 f = 0;
    if (ep->t >= 0) {
      i64 s = ep->t / 10000000;
      f = ep->t % 10000000;
      civ(s / 86400, &y, &m, &d);
      r = (int)(s % 86400);
    }
    if (g->ver > 2) {
      *o++ = '>';
      if (ep->t >= 0) {
        *o++ = ' ';
        o = dn(o, y, 4);
        *o++ = ' ';
        o = d2(o, m, st & 8);
        *o++ = ' ';
        o = d2(o, d, st & 8);
        *o++ = ' ';
        o = d2(o, r / 3600, st & 32);
        *o++ = ' ';
        o = d2(o, r / 60 % 60, st & 32);
        *o++ = ' ';
        o = d2(o, r % 60, !(st & 1));
        *o++ = '.';
        o = dn(o, f, 7);
      } else {
        memset(o, ' ', 28);
        o += 28;
      }
      *o++ = ' ';
      *o++ = ' ';
      *o++ = '0' + ep->flag;
      o += sprintf(o, "%3d", ep->ns);
    } else {
      if (ep->t >= 0) {
        *o++ = ' ';
        o = d2(o, y % 100, 0);
        *o++ = ' ';
        o = d2(o, m, !(st & 8));
        *o++ = ' ';
        o = d2(o, d, !(st & 8));
        *o++ = ' ';
        o = d2(o, r / 3600, !(st & 32));
        *o++ = ' ';
        o = d2(o, r / 60 % 60, !(st & 32));
        *o++ = ' ';
        o = d2(o, r % 60, !(st & 1));
        *o++ = '.';
        o = dn(o, f, 7);
      } else {
        memset(o, ' ', 26);
        o += 26;
      }
      *o++ = ' ';
      *o++ = ' ';
      *o++ = '0' + ep->flag;
      o += sprintf(o, "%3d", ep->ns);
    }
    int ev = ep->flag > 1 && ep->flag < 6;
    int w = g->ver > 2 ? 12 : 9;
    u64 one = g->ver > 2 ? 1000000000000ULL : 1000000000ULL;
    char ck[40];
    int cn = 0;
    if (ep->hasclk) {
      u64 c = ep->clk < 0 ? -(u64)ep->clk : (u64)ep->clk;
      char *z = ck;
      if (ep->clk < 0) *z++ = '-';
      if (!(c < one && (st & 16))) z += sprintf(z, "%d", (int)(c / one));
      *z++ = '.';
      z = dn(z, c % one, w);
      cn = (int)(z - ck);
    }
    if (g->ver > 2) {
      if (cn) {
        int pad = 21 - cn;
        while (pad-- > 0) *o++ = ' ';
        memcpy(o, ck, cn);
        o += cn;
      }
      if (ep->pico) {
        if (!cn) memset(o, ' ', 21), o += 21;
        *o++ = ' ';
        o = dn(o, (u64)ep->pico - 1, 5);
      }
      *o++ = '\n';
    } else {
      int n = ev ? 0 : ep->ns;
      int pos = 32;
      for (int k = 0; k < n; k++) {
        if (k && k % 12 == 0) {
          *o++ = '\n';
          memset(o, ' ', 32);
          o += 32;
        }
        int id = g->rs[ep->r0 + k];
        *o++ = id < MPRN && (st & 128) ? ' ' : SYSC[id / MPRN];
        o = d2(o, id % MPRN, st & 64);
        if (k < 12) pos += 3;
        if (cn && (k == 11 || k == n - 1) && k < 12) {
          int pad = 68 + 12 - cn - pos;
          while (pad-- > 0) *o++ = ' ';
          memcpy(o, ck, cn);
          o += cn;
        }
      }
      *o++ = '\n';
    }
    if (ev) {
      if (ep->txtn) memcpy(o, g->txt + ep->txt0, ep->txtn);
      g->on = (size_t)(o - g->O) + ep->txtn;
      continue;
    }
    for (int k = 0; k < ep->ns; k++) {
      int id = g->rs[ep->r0 + k], n = g->nsig[id / MPRN];
      size_t b = g->ro[ep->r0 + k];
      char *l0 = o;
      if (g->ver > 2) {
        *o++ = SYSC[id / MPRN];
        o = d2(o, id % MPRN, st & 64);
        l0 = o;
      }
      for (int j = 0; j < n; j++) {
        if (g->ver == 2 && j && j % 5 == 0) {
          while (o > l0 && o[-1] == ' ') o--;
          *o++ = '\n';
          l0 = o;
        }
        if (g->PR[b + j]) outval(o, g->V[b + j], st);
        else memset(o, ' ', 14);
        o[14] = g->LI[b + j] ? '0' + g->LI[b + j] - 1 : ' ';
        o[15] = g->SI[b + j] ? '0' + g->SI[b + j] - 1 : ' ';
        o += 16;
      }
      while (o > l0 && o[-1] == ' ') o--;
      *o++ = '\n';
    }
    g->on = (size_t)(o - g->O);
  }
}
/* ---------- exactness layer ---------- */
typedef struct {
  char *p;
  size_t n, c;
} Buf;
static void bput(Buf *b, const char *s, size_t n) {
  if (b->n + n > b->c) {
    b->c = (b->n + n) * 3 / 2 + 65536;
    b->p = realloc(b->p, b->c);
  }
  memcpy(b->p + b->n, s, n);
  b->n += n;
}
static void bpad(Buf *b, int n) {
  while (n > 0) {
    int k = n > 32 ? 32 : n;
    bput(b, "                                ", k);
    n -= k;
  }
}
static int fixlines(Gz *g, const char *raw, size_t n, Buf *z) {
  RC *r = &g->rc;
  Bm *tb = g->bm;
  int exact = g->enc ? n == g->on && !memcmp(raw, g->O, n) : 0;
  exact = asym(r, tb, 900, exact, 1);
  if (exact) return 1;
  const char *O = g->O, *q0 = raw, *re = raw + n;
  size_t o = 0, no = g->on;
  i64 cnt = 0;
  int endnl = 1;
  int ll[256] = {0};
  u8 lf[256] = {0}, lk[256] = {0};
  int pcr = 0, pd = 0;
  if (g->enc) {
    for (const char *q = raw; q < re; q++) cnt += *q == '\n';
    if (n && raw[n - 1] != '\n') {
      cnt++;
      endnl = 0;
    }
  }
  cnt = lim(aint(r, tb, 901, cnt), 0, (i64)g->nin + 1);
  endnl = asym(r, tb, 902, endnl, 1);
  for (i64 i = 0; i < cnt; i++) {
    const char *oq = o < no ? memchr(O + o, '\n', no - o) : 0;
    size_t oe = oq ? (size_t)(oq - O) : no, ob = oe;
    while (ob > o && (O[ob - 1] == ' ' || O[ob - 1] == '\r')) ob--;
    int ol = (int)(ob - o), L = 0, cr = 0, b = 0, df = 0;
    const char *q = q0;
    if (g->enc) {
      q = memchr(q0, '\n', re - q0);
      if (!q) q = re;
      L = (int)(q - q0);
      if (L && q0[L - 1] == '\r') {
        cr = 1;
        L--;
      }
      b = L;
      while (b && q0[b - 1] == ' ') b--;
      df = b != ol || memcmp(q0, O + o, b);
    }
    df = asym(r, tb, 903 + pd, df, 1);
    pd = df;
    int c0;
    if (df) {
      b = (int)lim(aint(r, tb, 906, b), 0, (i64)g->nin);
      int c1 = 0;
      char *s = malloc(b + 1);
      for (int k = 0; k < b; k++) {
        int up = k < ol ? O[o + k] & 255 : 0;
        int same = asym(r, tb, 40000 + (c1 == 256), g->enc ? (q0[k] & 255) == up : 0, 1);
        int x;
        if (same) {
          x = up;
          c1 = 256;
        } else {
          x = asym(r, tb, 1000 + c1, g->enc ? q0[k] & 255 : 0, 8);
          c1 = x;
        }
        s[k] = (char)x;
      }
      if (!g->enc) bput(z, s, b);
      free(s);
      c0 = 1;
    } else {
      b = ol;
      c0 = ol ? O[o] & 255 : 0;
      if (!g->enc) bput(z, O + o, b);
    }
    int k = L - b;
    int h = asym(r, tb, 2000 + c0 * 2 + lk[c0], k > 0, 1);
    lk[c0] = h;
    if (h) {
      int sm = asym(r, tb, 3000 + c0 * 2 + lf[c0], L == ll[c0], 1);
      lf[c0] = sm;
      if (sm) L = ll[c0];
      else {
        k = (int)lim(aint(r, tb, 4000 + c0, k), 0, (i64)g->nin - b);
        L = b + k;
      }
      ll[c0] = L;
    } else L = b;
    cr = asym(r, tb, 5000 + pcr * 256 + c0, cr, 1);
    pcr = cr;
    if (!g->enc) {
      bpad(z, L - b);
      if (cr) bput(z, "\r", 1);
      if (i < cnt - 1 || endnl) bput(z, "\n", 1);
      if (z->n > g->nin) damaged();
      rc_over(r);
    }
    q0 = q + 1;
    o = oe < no ? oe + 1 : no;
  }
  return 0;
}
static int score(Gz *g) {
  int sc = 0;
  const char *r = g->in + g->nh, *re = g->in + g->nin, *O = g->O;
  size_t o = 0;
  while (o < g->on && r < re) {
    const char *q = memchr(r, '\n', re - r);
    if (!q) q = re;
    const char *oq = memchr(O + o, '\n', g->on - o);
    size_t oe = (size_t)(oq - O);
    int a = (int)(q - r), b = (int)(oe - o);
    while (a && (r[a - 1] == ' ' || r[a - 1] == '\r')) a--;
    while (b && O[o + b - 1] == ' ') b--;
    sc += a == b && !memcmp(r, O + o, a);
    r = q + 1;
    o = oe + 1;
  }
  return sc;
}
/* ---------- value grids ---------- */
INL i64 tok(Gz *g, int s, int j, i64 v) {
  int m = g->gm[s][j];
  if (m == 1000) return v;
  i64 a = v < 0 ? -v : v;
  i64 k = a / 1000 * m + g->gidx[s][j][a % 1000];
  return v < 0 ? -k : k;
}
/* largest value of a 14 character field, in 0.001 units (14 digits and no decimal point), and largest residual */
#define VMAX 100000000000000000LL
#define YMAX (VMAX + VMAX / 10)
INL i64 frk(Gz *g, int s, int j, i64 k) {
  int m = g->gm[s][j];
  if (m == 1000) return lim(k, -VMAX, VMAX);
  i64 a = k < 0 ? -k : k;
  lim(a / m, 0, VMAX / 1000);
  i64 v = a / m * 1000 + g->gval[s][j][a % m];
  return k < 0 ? -v : v;
}
static void findgrid(Gz *g) {
  static int cn[NSYS][MSIG];
  memset(cn, 0, sizeof cn);
  double ds[NSYS][MSIG];
  memset(ds, 0, sizeof ds);
  i64 *pv = calloc((size_t)NSATS * MSIG, 8);
  int *pe = calloc((size_t)NSATS * MSIG, 4);
  for (int e = 0; e < g->nE; e++)
    for (int i = 0; i < (EV(g->E[e].flag) ? 0 : g->E[e].ns); i++) {
      int r = g->E[e].r0 + i, id = g->rs[r], s = id / MPRN;
      size_t b = g->ro[r];
      for (int j = 0; j < g->nsig[s]; j++)
        if (g->PR[b + j] == 1) {
          i64 v = g->V[b + j];
          if (v < 0) v = -v;
          g->gmask[s][j][v % 1000] = 1;
          cn[s][j]++;
        }
      if (e < 400)
        for (int a = 0; a < g->no[s][3]; a++) {
          int j = g->ord[s][3][a];
          if (g->PR[b + j] != 1) continue;
          for (int c = 0; c < g->no[s][1]; c++) {
            int l = g->ord[s][1][c];
            if (g->sig[s][l][1] != g->sig[s][j][1] || g->PR[b + l] != 1) continue;
            size_t k = (size_t)id * MSIG + j;
            if (pe[k] == e && e) {
              double dl = (double)(g->V[b + l] - pv[k]), d = (double)g->V[b + j];
              if (dabs(dl) < 1e10 && dabs(d) > 1e5) ds[s][j] += (dl > 0) == (d > 0) ? 1 : -1;
            }
            pv[k] = g->V[b + l];
            pe[k] = e + 1;
            break;
          }
        }
    }
  for (int s = 0; s < NSYS; s++)
    for (int j = 0; j < g->nsig[s]; j++) {
      int m = 0;
      for (int i = 0; i < 1000; i++) m += g->gmask[s][j][i];
      g->gm[s][j] = (m == 0 || m > 300 || cn[s][j] < 8 * m) ? 1000 : m;
      g->dsg[s][j] = ds[s][j] > 0;
    }
  free(pv);
  free(pe);
}
static void gridcode(Gz *g) {
  RC *r = &g->rc;
  Bm *tb = g->bm;
  u8(*last)[1000] = calloc(256, 1000);
  for (int s = 0; s < NSYS; s++)
    for (int j = 0; j < g->nsig[s]; j++) {
      int T = g->sig[s][j][0] & 127;
      if (T == 'D') g->dsg[s][j] = asym(r, tb, 7000, g->dsg[s][j], 1);
      int u = asym(r, tb, 7100 + T, g->gm[s][j] != 1000, 1);
      if (!u) {
        g->gm[s][j] = 1000;
        continue;
      }
      int m = 0, run = 0;
      u8 *k = g->gmask[s][j];
      for (int i = 0; i < 1000; i++) {
        k[i] = (u8)asym(r, tb,
                        (7300 + T * 4 + last[T][i]) * 4096 +
                            (last[T][i] ? 0
                                        : (i >= 125 ? k[i - 125] : 2) * 9 + (i >= 250 ? k[i - 250] : 2) * 3 +
                                              (i >= 500 ? k[i - 500] : 2) + 27 * (run > 7 ? 7 : run)),
                        k[i], 1);
        last[T][i] = (u8)(1 + k[i]);
        run = k[i] ? 0 : run + 1;
        if (k[i]) {
          g->gidx[s][j][i] = (int16_t)m;
          g->gval[s][j][m] = (int16_t)i;
          m++;
        }
      }
      if (!m) damaged();
      g->gm[s][j] = m;
    }
  free(last);
}
static void *zalloc(size_t n) {
  char *p = calloc(1, n + 72);
  if (!p) {
    fprintf(stderr, "rnxz: out of memory\n");
    exit(9);
  }
  char *q = (char *)(((uintptr_t)p + 71) & ~(uintptr_t)63);
  ((void **)q)[-1] = p;
  return q;
}
static void zfree(void *q) {
  if (q) free(((void **)q)[-1]);
}
/* inputs of level 1: 8 of the 12, chosen for each role */
static const u8 SEL[5][8] = {{0, 1, 2, 3, 4, 5, 6, 7},
                             {0, 5, 6, 7, 8, 9, 11, 1},
                             {0, 1, 3, 4, 5, 6, 7, 8},
                             {0, 3, 4, 5, 6, 7, 8, 11},
                             {0, 3, 4, 5, 6, 7, 8, 9}};
#define NF (g->level < 2 ? 8 : 12)
#define PICK(r)                                                                                                        \
  do {                                                                                                                 \
    if (g->level < 2) {                                                                                                \
      Vt h_ = f;                                                                                                       \
      for (int q_ = 0; q_ < 8; q_++) f.d[q_] = h_.d[SEL[r][q_]];                                                       \
    }                                                                                                                  \
  } while (0)
#define NLV  3
#define LAM0 0.996
#define LAMP 0.995
#define LAMS 0.985
#define LAMD 0.985
#define MA   1.0
#define MB   0.2
#define MC   4.0
#define LAM1 0.982
/* ---------- prediction model ---------- */
/* frequency band of signal j */
#define BAND(j) ((unsigned)(g->sig[sy][j][1] - '0') > 9 ? 0 : g->sig[sy][j][1] - '0')
#define NTAB (36 * 128)
enum { C_SNR = 5, C_P0 = 6, C_PR = 7, C_PO = 8, C_CODE = 9, C_DOP = 10 };
INL double clampd(double x, double a, double b) { return x < a ? a : x > b ? b : x; }
/* receiver clock steps: whole milliseconds, as many receivers apply them, or any other step above 30 km */
#define MSM  (CV * 1e-3)
#define BIGT 3e4
INL double msstep(double e, double tol) {
  if (!(dabs(e) < 1e12)) return 0;
  double k = (double)rnd(e / MSM) * MSM;
  return dabs(e - k) < tol ? k : 0;
}
INL double clkstep(double T) {
  if (!(dabs(T) > BIGT && dabs(T) < 1e12)) return 0;
  double k = msstep(T, 3000);
  return k != 0 ? k : T;
}
INL double lim5(double x) { return dabs(x) > 5 ? 0 : x; }
/* code one value: v true value (0.001 units), p prediction, nh usable history, cell = scale by signal strength, nb =
 * log2 ratio seen on the previous signal */
INL i64 vcode(Gz *g, i64 v, double p, Ch *c, int cls, int sy, int sg, int nh, int snb, double nb) {

  RC *r = &g->rc;
  int m = g->gm[sy][sg];
  double pq = m == 1000 ? p : p * m * 0.001;
  if (!(pq < 4e15 && pq > -4e15)) pq = 0;
  i64 ip = rnd(pq);
  double fo = pq - (double)ip;
  i64 y = g->enc ? tok(g, sy, sg, v) - ip : 0;
  Cell *t = &g->tc[cls - 5][sy][sg][snb], *u = &g->ts[cls - 5][sy][sg];
  int hs = nh < 4 ? nh : 4;
  Cell *z0 = &g->st0[cls - 5][hs];
  if (nh == 0 || !u->n) {
    y = lim(aint(r, g->bm, 100 + cls * 5 + hs, y), -YMAX, YMAX);
    double e = dabs((double)y - fo);
    c->ns = 0;
    c->slow = c->fast = u->n ? (t->n > 8 ? t->v : u->v) : clampd(e, 0, 1e4);
    if (nh >= 3 && !u->n) {
      u->v = c->slow;
      u->n = 1;
    }
    c->lastz = 1;
    return frk(g, sy, sg, y + ip);
  }
  double tv = t->n > 8 ? t->v : (t->v * t->n + u->v * 4) / (t->n + 4.0);
  double la = tlog2(c->slow + 0.04), lb = tlog2(c->fast + 0.04), lt = tlog2(tv + 0.04);
  double *w = g->gw[cls];
  double ls = la + w[0] + w[1] * (lb - la) + w[2] * (lt - la) + w[3] * nb;
  if (hs < 4) ls = lt + (z0->n ? z0->v : hs == 3 ? 1.0 : 2.0);
  if (!(ls > -4)) ls = -4;
  if (ls > 38) ls = 38;
  double s = texp2(ls);
  int sh = 0, q;
  if (ls < 3) {
    q = (int)((ls + 4) * 4);
    if (q < 20) {
      int fr = (int)((fo + 0.5) * 4);
      if (fr > 3) fr = 3;
      if (fr < 0) fr = 0;
      q = q * 4 + fr;
    } else q = 80 + (q - 20);
  } else {
    int k = (int)ls;
    sh = k - 2;
    q = 100 + (int)(4 * (ls - k));
  }
  int un = hs < 4 ? 3 : c->ns < 16 ? 2 : dabs(lb - la) > 0.8 ? 1 : 0;
  Tab *T = &g->tab[(((un == 3 ? 33 + (cls > 7) : cls * 3 + un)) << 7) | q];
  if (!T->init) tab_init(T, s / (double)(1ull << sh), q < 80 ? fo : 0);
  i64 hf = sh ? 1ll << (sh - 1) : 0;
  i64 z = g->enc ? (y + hf) >> sh : 0;
  int sy_ = z > 31 || z < -31 ? 63 : (int)z + 31;
  sy_ = tab_code(r, T, sy_);
  if (sy_ == 63) z = lim(aint(r, g->bm, 200 + cls, z), -(YMAX >> sh) - 2, (YMAX >> sh) + 2);
  else z = sy_ - 31;
  if (sh) {
    u32 lo = (u32)((y + hf) & ((1ll << sh) - 1));
    if (sh > 24) {
      int a = sh - 24;
      u32 hi = rc_raw(r, (u32)(((y + hf) >> 24) & ((1ll << a) - 1)), a);
      lo = rc_raw(r, (u32)((y + hf) & 0xffffff), 24);
      y = z * (1ll << sh) + ((i64)hi << 24) + lo - hf;
    } else {
      lo = rc_raw(r, lo, sh);
      y = z * (1ll << sh) + lo - hf;
    }
  } else y = z;
  double e = dabs((double)y - fo), rz = e / s;
  c->lastz = hs < 4 ? 1 : rz;
  if (hs < 4) {
    double h = clampd(tlog2(e + 0.04) + 0.35 - lt, -3, 20);
    z0->n++;
    z0->v += (h - z0->v) / (z0->n < 30 ? z0->n : 30);
    if (e < tv * 8 + 3) {
      c->ns++;
      c->slow += (e - c->slow) / (c->ns + 3);
      c->fast += (e - c->fast) * 0.2;
    }
    return frk(g, sy, sg, y + ip);
  }
  double G = clampd(rz - 1, -1, 2) * 0.0015;
  w[0] += G;
  w[1] = clampd(w[1] + G * (lb - la), -0.5, 1.2);
  w[2] = clampd(w[2] + G * (lt - la), -0.5, 1.2);
  w[3] = clampd(w[3] + G * nb, -0.3, 0.8);
  double cl = c->slow * 6 + 3;
  if (e > cl) e = cl;
  c->fast += (e - c->fast) * 0.2;
  c->ns++;
  c->slow += (e - c->slow) * (c->ns < 28 ? RCP[c->ns + 2] : 0.033);
  cl = tv * 6 + 3;
  if (e > cl) e = cl;
  if (t->n < 200) t->n++;
  t->v += (e - t->v) * RCP[t->n];
  if (u->n < 400) u->n++;
  u->v += (e - u->v) * RCP[u->n];
  return frk(g, sy, sg, y + ip);
}
INL double zlog(const Ch *o) {
  double z = o->lastz;
  return clampd(tlog2(z + 0.25) + 0.1, -2, 3);
}
/* ---- filter handling: role 0 reference phase, 1 other phase, 2 code, 3 SNR, 4 Doppler ---- */
INL void need_rls(Gz *g, Ch *c, int rol, int sy, int sg, int n) {
  if (c->rol != rol + 1) {
    c->rol = rol + 1;
    c->wv = 0.03;
    c->er = 0;
    static const double L1[6] = {LAM0, LAMP, LAM1, LAMS, LAMD, 0.98};
    const Rls *w0 = &g->sw[rol][sy][sg];
    double l = L1[rol];
    if (g->level < 2) rls_init(&c->r, n, l, 1.0, w0->cnt ? w0 : 0);
    else {
      static const double M[3] = {MA, MB, MC};
      for (int k = 0; k < NXP; k++) {
        rls_init(k ? &c->rx[k - 1] : &c->r, n, 1 - (1 - l) * M[k], 1.0, w0->cnt ? w0 : 0);
        c->ev[k] = 1;
      }
    }
    c->e1 = 1;
  }
}
/* level 1: one filter; level 2: three filters with different memory, combined by their recent squared errors */
#define PW 12
#define ER 0.04
INL double fpred(Gz *g, Ch *c, const Vt *f, double xr, double *a, double *b) {
  (void)xr;
  *a = rls_pred(&c->r, f);
  *b = 0;
  c->p[0] = *a;
  if (g->level < 2) return *a;
  double s = 0, u = 0;
  for (int k = 0; k < NXP; k++) {
    if (k) c->p[k] = rls_pred(&c->rx[k - 1], f);
    double w = (c->ev[0] + 1e-12) / (c->ev[k] + 1e-12);
    double q = w;
    for (int i = 1; i < PW; i++) q *= w;
    s += q * c->p[k];
    u += q;
  }
  return s / u;
}
INL void fupd(Gz *g, Ch *c, int rol, int sy, int sg, const Vt *f, double t, double a, double b, double fl) {
  (void)b;
  double lim = 6 * c->e1 + fl, x = t - a, ax = dabs(x);
  c->e1 += ((ax < lim ? ax : lim) - c->e1) * 0.03;
  if (ax < 3 * lim) {
    rls_upd(&c->r, f, clampd(x, -lim, lim));
    if (g->level > 1)
      for (int k = 0; k < NXP; k++) {
        double y = clampd(t - c->p[k], -lim, lim);
        c->ev[k] += (y * y - c->ev[k]) * ER;
        if (k) rls_upd(&c->rx[k - 1], f, y);
      }
  }
  double z = clampd(x, -lim, lim);
  c->er = z;
  if (c->r.cnt > 40 && (c->r.cnt & 15) == 0) {
    Rls *w = &g->sw[rol][sy][sg];
    memcpy(w->w, c->r.w, sizeof w->w);
    w->cnt = 1;
  }
}
INL void push(double *h, double v) {
  for (int i = HX - 1; i > 0; i--) h[i] = h[i - 1];
  h[0] = v;
}
static double medsort(double *b, int n) {
  for (int i = 1; i < n; i++) {
    double v = b[i];
    int j = i;
    while (j > 0 && b[j - 1] > v) {
      b[j] = b[j - 1];
      j--;
    }
    b[j] = v;
  }
  return n & 1 ? b[n / 2] : (b[n / 2 - 1] + b[n / 2]) * 0.5;
}
static double cmode(const double *a, const double *w, int n) {
  if (!n) return 0;
  double b[256], d[256];
  memcpy(b, a, n * 8);
  double m = medsort(b, n);
  for (int i = 0; i < n; i++) d[i] = dabs(a[i] - m);
  double s = medsort(d, n) * 4 + 0.005, u = 0, v = 0;
  for (int i = 0; i < n; i++)
    if (dabs(a[i] - m) <= s) {
      u += w[i] * a[i];
      v += w[i];
    }
  return v > 0 ? u / v : m;
}
/* running common mode: sorted insertion, threshold from the previous epoch */
typedef struct {
  double b[256], a[256], w[256];
  int n;
  double thr;
} Cm;
INL double cm_add(Cm *q, double a, double w) {
  int j = q->n;
  while (j > 0 && q->b[j - 1] > a) {
    q->b[j] = q->b[j - 1];
    j--;
  }
  q->b[j] = a;
  q->a[q->n] = a;
  q->w[q->n] = w;
  int n = ++q->n;
  double m = n & 1 ? q->b[n / 2] : (q->b[n / 2 - 1] + q->b[n / 2]) * 0.5, u = 0, v = 0;
  for (int i = 0; i < n; i++)
    if (dabs(q->a[i] - m) <= q->thr) {
      u += q->w[i] * q->a[i];
      v += q->w[i];
    }
  return v > 0 ? u / v : m;
}
INL void cm_end(Cm *q) {
  if (q->n > 3) {
    double d[256], m = q->n & 1 ? q->b[q->n / 2] : (q->b[q->n / 2 - 1] + q->b[q->n / 2]) * 0.5;
    for (int i = 0; i < q->n; i++) d[i] = dabs(q->a[i] - m);
    double s = medsort(d, q->n) * 4 + 0.005;
    q->thr += (s - q->thr) * (q->thr > 100 ? 1 : 0.2);
  }
  q->n = 0;
}
/* SNR and code: level tracking with three smoothers */
typedef struct {
  double dev[MSIG], rs, *sm;
  int *sc;
  int pri[MSIG], np;
} Lev;
INL i64 level(Gz *g, i64 v, Ch *C, int cls, int rol, int sy, int sg, double DP, Lev *L, double p0, int snb,
              double isc) {
  Ch *c = &C[sg];
  Vt f = {{0}};
  double p, a = 0, b = 0, base = 0;
  int n = c->n;
  double *x = c->x;
  if (n > 0) {
    if (cls == C_CODE) DP += g->jc;
    if (DP != 0) {
      c->s1 += DP;
      c->s2 += DP;
      c->s3 += DP;
      for (int i = 0; i < NLV; i++) x[i] += DP;
    }
    base = c->s3;
    f.d[0] = (x[0] - base) * isc;
    f.d[1] = n > 1 ? (x[1] - base) * isc : 0;
    f.d[2] = n > 2 ? (x[2] - base) * isc : 0;
    f.d[3] = (c->s1 - base) * isc;
    f.d[4] = (c->s2 - base) * isc;
    for (int i = 0; i < 7; i++) f.d[5 + i] = i < L->np ? L->dev[i] * isc : 0;
    if (L->sm && L->sc[sg]) f.d[11] = L->sm[sg] / (L->sc[sg] + 1.0) * isc;
    if (n >= 2) {
      PICK(rol);
      need_rls(g, c, rol, sy, sg, NF);
      p = base + fpred(g, c, &f, L->np ? L->rs * isc / L->np : 0, &a, &b) / isc;
    } else p = x[0];
  } else p = p0;
  double nb = L->np ? zlog(&C[L->pri[L->np - 1]]) : 0;
  v = vcode(g, v, p * 1000, c, cls, sy, sg, n, snb, nb);
  double y = v * 0.001;
  if (cls == C_CODE && n >= 1 && dabs(y - p) < 1e12 && dabs(y - p) > 200 + 30 * c->slow / g->gm[sy][sg]) {
    /* step of a pseudorange: move its history; one or two milliseconds are expected in the other signals too */
    double J = y - p, Jm = msstep(J, 50);
    if (Jm != 0 && dabs(Jm) < 2.5 * MSM) {
      J = Jm;
      g->jc += J;
    } else if (dabs(DP + J) < g->mr) J = 0; /* the range rate was wrong, not the level */
    c->s1 += J;
    c->s2 += J;
    c->s3 += J;
    for (int i = 0; i < NLV; i++) x[i] += J;
    base += J;
    p += J;
  }
  if (n >= 2) fupd(g, c, rol, sy, sg, &f, (y - base) * isc, a, b, 2.0 / g->gm[sy][sg] * isc);
  if (!n) {
    c->s1 = c->s2 = c->s3 = y;
    for (int i = 0; i < NLV; i++) x[i] = y;
  } else {
    double r = n < 511 ? RCP[n + 1] : 0;
    c->s1 += (y - c->s1) * 0.4;
    c->s2 += (y - c->s2) * (r > 0.12 ? r : 0.12);
    c->s3 += (y - c->s3) * (r > 0.025 ? r : 0.025);
    for (int i = NLV - 1; i > 0; i--) x[i] = x[i - 1];
    x[0] = y;
  }
  if (n >= 2) L->rs += c->er / isc;
  {
    double z = n >= 2 ? (y - c->s3) : 0;
    L->dev[L->np] = z;
    if (n >= 4 && L->sm) {
      double lim = 4 * c->slow * 0.001 * 1000 / g->gm[sy][sg] + 1e-3;
      z = clampd(y - p, -lim, lim);
      L->sm[sg] += z;
      L->sc[sg]++;
    }
  }
  L->pri[L->np++] = sg;
  c->n++;
  return v;
}
/* epochs that are slightly off the regular interval: move the histories by rate*delta */
static void tshift(Gz *g, const int *sat, int ns, int k, double del) {
  for (int a = 0; a < ns; a++) {
    int id = sat[a], sy = id / MPRN;
    double DP = g->ss[id].rate * del;
    for (int j = 0; j < g->nsig[sy]; j++) {
      Ch *c = &g->C[id][j];
      if (c->ke != k - 1) continue;
      int T = g->sig[sy][j][0];
      if (T == 'L')
        for (int i = 0; i < HX; i++) c->x[i] += DP;
      else if (T == 'C') {
        c->s1 += DP;
        c->s2 += DP;
        c->s3 += DP;
        for (int i = 0; i < NLV; i++) c->x[i] += DP;
      }
    }
  }
}
static void model(Gz *g, Txt *TX) {
  RC *r = &g->rc;
  Bm *tb = g->bm;
  int enc = g->enc;
  for (int s = 0; s < NSYS; s++)
    for (int j = 0; j < MSIG; j++) {
      for (int q = 0; q < 256; q++) {
        int b = q / 24;
        g->ssm[s][j][q] = (u8)((b < 1 ? 1 : b > 9 ? 9 : b) + 1);
      }
      g->hm[s][j] = 1;
      g->hl[s][j] = 0.97f;
      g->hi[s][j] = 1;
      g->fmp[s][j] = 1;
    }
  for (int i = 0; i < 12; i++) {
    g->gw[i][0] = 0;
    g->gw[i][1] = 0.2;
    g->gw[i][2] = 0.4;
    g->gw[i][3] = 0.1;
  }
  int plist[256], npl = 0, cur[256], psame = 1;
  i64 pt = 0, pdt = 0, pclk = 0, pdc = 0, ppico = 1;
  static Cm qT, qW;
  memset(&qT, 0, sizeof qT);
  memset(&qW, 0, sizeof qW);
  qT.thr = qW.thr = 1e9;
  Rls *TR = zalloc(sizeof(Rls));
  rls_init(TR, 8, 0.998, 1.0, 0);
  double Te[8] = {0}, tes = 1;
  int Tn = 0;
  Ch *K = zalloc(sizeof(Ch));
  int etx = 0;
  int refj[256];
  double refx[256], bas[256], prd[256], fa[256], fb[256];
  u8 fw[256];
  Vt *fr = zalloc(256 * sizeof(Vt));
  /* epochs since the last large clock term, and since the last one that was not taken as a step */
  int k = -1, sbig = 99, sbad = 99;
  for (int ie = 0; ie < g->nE; ie++) {
    Ep *ep = &g->E[ie]; /* k counts regular epochs only, so events do not break the time series */
    ep->flag = asym(r, tb, 11, ep->flag, 4);
    int ev = EV(ep->flag), ht = ev ? ep->flag == 8 ? 0 : asym(r, tb, 9, ep->t >= 0, 1) : asym(r, tb, 8, ep->t >= 0, 1);
    i64 d, et = ep->t;
    if (!ht) et = -1;
    else if (ev) et = lim(wadd(pt, aint(r, tb, 7, enc ? et - pt : 0)), 0, INT64_MAX);
    else et = lim(wadd(wadd(pt, pdt), aint(r, tb, 10, enc ? wadd(et - pt, -pdt) : 0)), 0, INT64_MAX);
    rc_over(r);
    ep->t = et;
    double dt = 1;
    int samedt = 0;
    if (!ev) {
      k++;
      if (ht) {
        i64 D = et - pt;
        dt = (double)D * 1e-7;
        double h = (double)pdt * 1e-7;
        double del = dt - h;
        if (D > 0 && pdt > 0 && dabs(del) <= 0.01 * h) {
          samedt = 1;
          if (dabs(del) > 2e-7) tshift(g, cur, npl, k, del);
          dt = h;
        } else if (k) pdt = D;
        pt = et;
      }
      if (!(dt > 1e-6)) dt = 1e-6;
    }
    ep->hasclk = ep->flag == 8 ? 0 : asym(r, tb, 12, ep->hasclk, 1);
    if (ep->hasclk) {
      i64 e = wadd(pclk, pdc); /* clock fields of damaged lines can hold any number */
      d = aint(r, tb, 13, enc ? wsub(ep->clk, e) : 0);
      i64 c = wadd(d, e);
      pdc = wsub(c, pclk);
      pclk = c;
      ep->clk = c;
    }
    if (g->sty & SPICO && ep->flag != 8 && asym(r, tb, 910, ep->pico > 0, 1)) {
      ppico = lim(wadd(ppico, aint(r, tb, 911, enc ? ep->pico - ppico : 0)), 1, 100000);
      ep->pico = (int)ppico;
    }
    if (EV(ep->flag)) {
      ep->ns = (int)lim(aint(r, tb, 14, ep->ns), 0, 999);
      ep->txtn = (int)lim(aint(r, tb, 15, ep->txtn), 0, (i64)g->nin + 16 - etx);
      if (!enc) {
        if (g->ntx + ep->txtn > g->ctx) {
          g->ctx = (g->ntx + ep->txtn) * 2 + 100;
          g->txt = realloc(g->txt, g->ctx);
        }
        g->ntx += ep->txtn;
      }
      txcode(r, TX, g->txt + etx, ep->txtn, 1);
      ep->txt0 = etx;
      etx += ep->txtn;
      continue;
    }
    if (!enc) ep->r0 = g->nR;
    const u16 *rs = enc ? g->rs + ep->r0 : 0;
    int same = 1, ns;
    if (enc) {
      if (ep->ns != npl) same = 0;
      else
        for (int i = 0; i < npl; i++)
          if (rs[i] != plist[i]) {
            same = 0;
            break;
          }
    }
    same = asym(r, tb, 16 + psame, same, 1);
    psame = same;
    if (same) {
      ns = npl;
      memcpy(cur, plist, npl * sizeof(int));
    } else {
      ns = (int)lim(wadd(npl, aint(r, tb, 18, enc ? ep->ns - npl : 0)), 0, 250);
      int pi = 0, ls = 1;
      for (int i = 0; i < ns; i++) {
        int id = enc ? rs[i] : 0, sk = 7;
        if (enc)
          for (int j = 0; j < 7 && pi + j < npl; j++)
            if (plist[pi + j] == id) {
              sk = j;
              break;
            }
        sk = asym(r, tb, 20 + ls, sk, 3);
        ls = sk == 0 ? 1 : sk == 7 ? 2 : 3;
        if (sk < 7) {
          cur[i] = plist[lim(pi + sk, 0, npl - 1)];
          pi += sk + 1;
        } else {
          int pv = i ? cur[i - 1] : 0;
          int sm = asym(r, tb, 30, enc ? id / MPRN == pv / MPRN && id > pv : 0, 1);
          if (sm) cur[i] = pv + 1 + asym(r, tb, 31, id - pv - 1, 7);
          else cur[i] = asym(r, tb, 32, id, 10);
          lim(cur[i], 0, NSATS - 1);
        }
      }
    }
    ep->ns = ns;
    if (!enc) {
      lim((i64)g->nR + ns, 0, (i64)(g->nin / 3) + 1); /* every record has at least three characters */
      for (int i = 0; i < ns; i++) putrec(g, cur[i]);
    }
    memcpy(plist, cur, ns * sizeof(int));
    npl = ns;
    const u32 *ro = g->ro + ep->r0;
    double esm[NSYS][MSIG] = {{0}};
    int esc[NSYS][MSIG] = {{0}};
    /* pass 1: which values exist, SNR, flags */
    for (int i = 0; i < ns; i++) {
      int id = cur[i], sy = id / MPRN, ng = g->nsig[sy];
      size_t b = ro[i];
      if (!g->C[id]) {
        g->C[id] = zalloc((ng + 1) * sizeof(Ch));
        if (g->level > 1) {
          Rls *x = zalloc((ng + 1) * (NXP - 1) * sizeof(Rls));
          for (int j = 0; j <= ng; j++) g->C[id][j].rx = x + j * (NXP - 1);
        }
        for (int j = 0; j < ng; j++) g->C[id][j].ke = -9;
      }
      Ch *C = g->C[id];
      Sst *st = &g->ss[id];
      u8 *pr = g->PR + b, *li = g->LI + b, *si = g->SI + b;
      i64 *V = g->V + b;
      int eq = 1;
      if (enc)
        for (int j = 0; j < ng; j++)
          if (pr[j] != (C[j].hp & 3)) {
            eq = 0;
            break;
          }
      eq = asym(r, tb, 40 + (st->pf & 7) * NSYS + sy, eq, 1);
      st->pf = (u8)(st->pf * 2 + eq);
      if (eq)
        for (int j = 0; j < ng; j++) pr[j] = (u8)(C[j].hp & 3);
      else {
        int p1 = 0;
        for (int j = 0; j < ng; j++) {
          int h = C[j].hp & 63;
          int x = pr[j];
          int nz =
              asym(r, tb, 20000 + ((sy * MSIG + j) * 4 + (p1 & 3)) * 4 + ((h & 3) ? 1 : 0) + ((h >> 2 & 3) ? 2 : 0),
                   x > 0, 1);
          if (nz) nz = 1 + asym(r, tb, 30000 + (sy * MSIG + j) * 4 + (h & 3), x == 2, 1);
          pr[j] = (u8)nz;
          p1 = ((h & 3) > 0) != (nz > 0) ? 1 + (nz > 0) : 0;
        }
      }
      for (int j = 0; j < ng; j++) {
        Ch *c = &C[j];
        c->hp = (c->hp << 2) | pr[j];
        if (pr[j] != 1 || c->ke != k - 1 || !samedt) c->n = 0;
      }
      Lev L;
      L.np = 0;
      L.rs = 0;
      L.sm = esm[sy];
      L.sc = esc[sy];
      for (int a = 0; a < g->no[sy][0]; a++) {
        int j = g->ord[sy][0][a];
        if (pr[j] != 1) continue;
        V[j] = level(g, V[j], C, C_SNR, 3, sy, j, 0, &L, L.np ? V[L.pri[L.np - 1]] * 0.001 : 40, 0, 2.0);
        C[j].ke = k;
      }
      /* loss-of-lock and strength digits: easy ones are covered by one common flag per satellite, hard ones are coded
       * one by one */
      u8 el[MSIG], es[MSIG];
      int sb[MSIG];
      eq = 1;
      const u8 *mp = g->fmp[sy], *hd = g->fhd[sy];
      const signed char *tw = g->tw[sy];
      int anyh = 0, pl = 0;
      for (int j = 0; j < ng; j++) {
        int q = 0;
        if (pr[j]) {
          int sm = g->smap[sy][j];
          if (sm >= 0 && pr[sm] == 1) {
            q = (int)((u32)V[sm] / 250u);
            q = q < 1 ? 1 : q > 255 ? 255 : q;
          }
          anyh |= hd[j];
        }
        sb[j] = q;
      }
      if (anyh)
        for (int j = 0; j < ng; j++)
          if (pr[j] && hd[j]) {
            int id_ = sy * MSIG + j;
            if (hd[j] & 1) {
              int a = C[j].li;
              li[j] = (u8)asym(r, tb, 40000 + id_ * 64 + a * 4 + pl, li[j], 4);
              pl = li[j] == 0 ? 1 : li[j] == a ? 2 : 3;
            }
            if (hd[j] & 2) {
              int L = C[j].ss, t = tw[j], kn = t >= 0 && pr[t] && (hd[t] & 2);
#define C3(x) ((x) < 0 ? 0 : (x) == 0 ? 1 : 2)
              int M = sb[j] ? g->ssm[sy][j][sb[j]] : 12,
                  cx = ((id_ * 4 + (sb[j] ? C3(M - L) : 3)) * 4 + (kn ? C3(si[t] - C[t].ss) : 3)) * 4 +
                       (kn ? C3(si[t] - L) : 3);
              int dl = si[j] - L, q = dl == 0 ? 0 : dl == -1 ? 1 : dl == 1 ? 2 : 3;
              q = asym2(r, tb, 100000 + cx, 200000 + (id_ * 16 + L) * 16 + M, q, 2);
              if (q < 3) si[j] = (u8)((L + (q == 0 ? 0 : q == 1 ? -1 : 1)) & 15);
              else si[j] = (u8)asym(r, tb, 70000 + id_, si[j], 4);
            }
          }
      for (int j = 0; j < ng; j++) {
        if (!pr[j]) {
          el[j] = es[j] = 0;
          if (enc && (li[j] | si[j])) eq = 0;
        } else {
          int h = hd[j], t = tw[j];
          el[j] = C[j].li;
          es[j] = mp[j] == 1 && sb[j]             ? g->ssm[sy][j][sb[j]]
                  : mp[j] == 2 && t >= 0 && pr[t] ? ((hd[t] & 2) ? si[t] : es[t])
                                                  : C[j].ss;
          if (enc && ((!(h & 1) && li[j] != el[j]) || (!(h & 2) && si[j] != es[j]))) eq = 0;
        }
      }
      eq = asym(r, tb, 400 + (st->ff & 15), eq, 1);
      st->ff = (u8)(st->ff * 2 + eq);
      if (eq && !anyh) {
        memcpy(li, el, ng);
        memcpy(si, es, ng);
      } else
        for (int j = 0, q = 0; j < ng; j++) {
          int h = pr[j] ? hd[j] : 0;
          if (!(h & 1)) {
            if (eq) li[j] = el[j];
            else {
              int x = asym(r, tb, 500 + (pr[j] > 0) * 4 + q, li[j] != el[j], 1);
              if (x) li[j] = (u8)asym(r, tb, 600 + el[j], li[j], 4);
              else li[j] = el[j];
              q = x ? 3 : 0;
            }
          }
          if (!(h & 2)) {
            if (eq) si[j] = es[j];
            else {
              int x = asym(r, tb, 700 + (pr[j] > 0) * 2 + (sb[j] > 0), si[j] != es[j], 1);
              if (x) si[j] = (u8)asym(r, tb, 800 + es[j], si[j], 4);
              else si[j] = es[j];
            }
          }
        }
      if (eq && !anyh && (++g->fcnt[sy] & 7)) {
        for (int j = 0; j < ng; j++)
          if (pr[j]) C[j].ss = si[j];
      } else
        for (int j = 0; j < ng; j++)
          if (pr[j]) {
            float *hl = &g->hl[sy][j], *hm = &g->hm[sy][j], *ht = &g->ht[sy][j];
            g->hi[sy][j] += ((li[j] == C[j].li) - g->hi[sy][j]) * 0.03f;
            int q = sb[j];
            if (q) {
              *hm += ((si[j] == g->ssm[sy][j][q]) - *hm) * 0.03f;
              g->ssm[sy][j][q] = si[j];
            } else *hm *= 0.97f;
            *hl += ((si[j] == C[j].ss) - *hl) * 0.03f;
            int t = tw[j];
            if (t >= 0 && pr[t]) *ht += ((si[j] == si[t]) - *ht) * 0.03f;
            else *ht *= 0.97f;
            C[j].li = li[j];
            C[j].ss = si[j];
            int b_ = *hm >= *hl ? 1 : 0;
            float v = b_ ? *hm : *hl;
            if (*ht > v) {
              b_ = 2;
              v = *ht;
            }
            g->fmp[sy][j] = (u8)b_;
            g->fhd[sy][j] = (u8)((g->hi[sy][j] < 0.99f ? 1 : 0) | (v < 0.98f ? 2 : 0));
          }
    }
    /* pass 2: reference phase of every satellite, receiver clock */
    double Tp = 0;
    Vt tf = {0};
    for (int q = 0; q < 6; q++) tf.d[q] = Te[q] * 20;
    double Tpr = Tn >= 9 ? rls_pred(TR, &tf) * 0.05 : 0;
    int ni = 0;
    double i3[256], iw[256];
    for (int i = 0; i < ns; i++) {
      int id = cur[i], sy = id / MPRN;
      size_t b = ro[i];
      Ch *C = g->C[id];
      u8 *pr = g->PR + b;
      i64 *V = g->V + b;
      int ref = -1;
      for (int a = 0; a < g->no[sy][1]; a++) {
        int j = g->ord[sy][1][a];
        if (pr[j] == 1 && (ref < 0 || (C[j].n > C[ref].n && C[ref].n < 6))) ref = j;
      }
      refj[i] = ref;
      if (ref < 0) continue;
      Ch *c = &C[ref];
      double *x = c->x, un = g->lam[id][BAND(ref)] * 0.001, p, base = 0;
      int n = c->n;
      fw[i] = 0;
      Vt *f = &fr[i];
      if (n >= 3) {
        base = 3 * x[0] - 3 * x[1] + x[2];
        p = base;
        if (n >= 4) {
          for (int q = 0; q < 6; q++)
            f->d[q] = n >= 4 + q && q + 3 < HX ? (x[q] - 3 * x[q + 1] + 3 * x[q + 2] - x[q + 3]) * 50 : 0;
          for (int q = 6; q < 12; q++) f->d[q] = 0;
          need_rls(g, c, 0, sy, ref, 8);
          p += fpred(g, c, f, 0, &fa[i], &fb[i]) * 0.02;
          fw[i] = 1;
        }
      } else if (n == 2) p = 2 * x[0] - x[1];
      else if (n == 1) p = x[0] + g->ss[id].rate * dt - (ni ? Tp - (sbig >= 4 ? clkstep(Tp) : 0) : Tpr);
      else {
        p = 0;
        for (int a = 0; a < g->no[sy][2]; a++) {
          int j = g->ord[sy][2][a];
          if (C[j].n > 0 && C[j].ke == k - 1) {
            p = C[j].x[0];
            break;
          }
        }
      }
      int sm = g->smap[sy][ref], q = 0;
      if (sm >= 0 && pr[sm] == 1) {
        q = (int)(V[sm] / 1000);
        q = q < 0 ? 0 : q > 63 ? 63 : q;
      }
      i64 v;
      if (!ni) {
        double Tc = Tpr;
        K->n = n;
        v = vcode(g, V[ref], (p + Tc) / un, K, C_P0, sy, ref, n >= 4 ? K->n : n, 0, 0);
        c->lastz = 1;
      } else v = vcode(g, V[ref], (p + Tp) / un, c, C_PR, sy, ref, n, q, ni < 4 ? 1.0 / ni : 0);
      V[ref] = v;
      double xr = v * un;
      refx[i] = xr;
      prd[i] = p;
      bas[i] = base;
      if (n >= 4) {
        double sc = c->wv;
        i3[ni] = xr - base;
        iw[ni] = 1 / (sc * sc + 1e-7);
        Tp = cm_add(&qT, xr - p, iw[ni]);
        ni++;
      }
    }
    cm_end(&qT);
    double T = cmode(i3, iw, ni), J = sbig >= 4 ? clkstep(T) : 0;
    int big = dabs(T) > BIGT;
    sbig = big ? 0 : sbig + 1;
    sbad = big && J == 0 ? 0 : sbad + 1;
    g->jc = 0;
    if (Tn >= 9 && ni && !(big && J == 0)) {
      double z = (T - J - Tpr) * 20, lim = tes * 8 + 0.4;
      z = clampd(z, -lim, lim);
      tes += (dabs(z) - tes) * 0.03;
      rls_upd(TR, &tf, z);
    }
    for (int q = 7; q > 0; q--) Te[q] = Te[q - 1];
    Te[0] = Tn >= 3 && !(big && J == 0) ? T - J : 0;
    Tn++;
    for (int i = 0; i < ns; i++)
      if (refj[i] >= 0 && fw[i]) {
        int id = cur[i];
        Ch *c = g->C[id] + refj[i];
        {
          double z = dabs(refx[i] - prd[i] - Tp);
          if (z > c->wv * 6 + 0.01) z = c->wv * 6 + 0.01;
          c->wv += (z - c->wv) * 0.05;
        }
        fupd(g, c, 0, id / MPRN, refj[i], &fr[i], (refx[i] - T - bas[i]) * 50, fa[i], fb[i], 0.2);
      }
    /* pass 3: other phases, codes, Doppler */
    double Wp = 0;
    int nd = 0;
    for (int i = 0; i < ns; i++) {
      int id = cur[i], sy = id / MPRN;
      size_t b = ro[i];
      Ch *C = g->C[id];
      u8 *pr = g->PR + b;
      i64 *V = g->V + b;
      Sst *st = &g->ss[id];
      const double *lam = g->lam[id];
      int ref = refj[i];
      double dR = st->rate * dt - T + J, dI = 0, lr = 0, xr = 0, dxr = 0, inr = 0;
      int okI = 0, slip = 0;
      Ch *cr = 0;
      int pp[MSIG], np = 0;
      double dg[MSIG], xs[MSIG], rsum = 0;
      int ms[MSIG];
#define SNRB(j)                                                                                                        \
  ({                                                                                                                   \
    int s_ = g->smap[sy][j], q_ = 0;                                                                                   \
    if (s_ >= 0 && pr[s_] == 1) {                                                                                      \
      q_ = (int)(V[s_] / 1000);                                                                                        \
      q_ = q_ < 0 ? 0 : q_ > 63 ? 63 : q_;                                                                             \
    }                                                                                                                  \
    q_;                                                                                                                \
  })
      if (ref >= 0) {
        cr = &C[ref];
        lr = lam[BAND(ref)];
        xr = refx[i] - T;
        inr = xr - prd[i];
        if (cr->n >= 3 && dabs(inr) > 0.3 + 20 * cr->slow * lr * 0.001) slip = 1;
        if (cr->n >= 1) {
          dxr = (slip ? prd[i] : xr) - cr->x[0];
          dR = dxr;
        }
        for (int a = 0; a < g->no[sy][1]; a++) {
          int j = g->ord[sy][1][a];
          if (j == ref || pr[j] != 1) continue;
          Ch *c = &C[j];
          double lm = lam[BAND(j)], un = lm * 0.001, p, g1 = 0, fa1 = 0, fb1 = 0;
          const double *y = c->x, *x = cr->x;
          int m = c->n < cr->n ? c->n : cr->n, w = 0;
          Vt f = {{0}};
          if (m >= 1) {
            double G[HX];
            int h = m < 8 ? m : 8;
            for (int q = 0; q < h; q++) G[q] = y[q] - x[q];
            for (int q = h; q < HX; q++) G[q] = 0;
            g1 = G[0];
            double av = 0;
            for (int q = 0; q < h; q++) av += G[q];
            for (int q = 0; q < 5; q++) f.d[q] = m >= q + 2 ? (G[q] - G[q + 1]) * 200 : 0;
            f.d[5] = (av / h - g1) * 200;
            for (int q = 0; q < 3; q++) f.d[6 + q] = q < np ? dg[q] * 200 : 0;
            f.d[9] = np ? C[pp[0]].dev * 200 : 0;
            f.d[10] = np > 1 ? C[pp[1]].dev * 200 : 0;
            f.d[11] = slip || cr->n < 4 ? 0 : inr * 200;
            p = g1;
            if (m >= 2) {
              PICK(1);
              need_rls(g, c, 1, sy, j, NF);
              p += fpred(g, c, &f, np ? rsum / np : 0, &fa1, &fb1) * 0.005;
              w = 1;
            }
            if (dabs(p - g1) > 1) p = g1;
            p += xr + T;
          } else if (c->n >= 2) p = 2 * y[0] - y[1] + T;
          else p = refx[i];
          i64 v = vcode(g, V[j], p / un, c, C_PO, sy, j, m, SNRB(j), zlog(np ? &C[pp[np - 1]] : cr));
          V[j] = v;
          double xj = v * un - T, e = m >= 1 ? xj - xr - g1 : 0;
          int bd = dabs(e) > 0.5;
          if (w && !bd) {
            fupd(g, c, 1, sy, j, &f, e * 200, fa1, fb1, 0.6);
            rsum += c->er;
          }
          dg[np] = m >= 1 && !bd ? e : 0;
          xs[np] = xj;
          ms[np] = bd;
          pp[np++] = j;
          if (!okI && m >= 1 && !bd && BAND(j) != BAND(ref)) {
            dI = -e / (lm * lm - lr * lr);
            okI = 1;
          }
        }
      }
      if (!okI) dI = st->dI;
      if (ref >= 0 && cr->n >= 1) dR = dxr + lr * lr * dI;
      for (int q = 0; q < np; q++) C[pp[q]].dev = dg[q];
      double ds[MSIG], dsum = 0;
      int dj = -1, nq = 0, vok = 0;
      for (int ph = 0; ph < 2; ph++)
        if ((ph == 0) == (ref >= 0)) {
          Lev L;
          L.np = 0;
          L.rs = 0;
          L.sm = 0;
          L.sc = 0;
          g->mr = ref < 0 && !nq ? 1200 * dt : 0;
          double DP1 = 0;
          for (int a = 0; a < g->no[sy][2]; a++) {
            int j = g->ord[sy][2][a];
            if (pr[j] != 1) continue;
            double lm = lam[BAND(j)];
            if (!L.np) DP1 = dR + T + lm * lm * dI + g->jc;
            V[j] = level(g, V[j], C, C_CODE, 2, sy, j, dR + T + lm * lm * dI, &L,
                         L.np       ? V[L.pri[L.np - 1]] * 0.001
                         : ref >= 0 ? refx[i]
                                    : 2.2e7,
                         SNRB(j), 3.0);
            C[j].ke = k;
          }
          if (g->mr > 0 && L.np) { /* range rate from the pseudorange itself */
            const Ch *c = &C[L.pri[0]];
            double z = (DP1 - J + c->x[0] - c->x[1]) / dt;
            if (c->n >= 2 && dabs(z) < 1200) st->rate = z;
          }
        } else {
          /* Doppler in m/s */
          double vb = 0, d3 = 0, d1 = 0;
          if (ref >= 0 && cr->n >= 4 && !slip && sbad >= 5) {
            const double *x = cr->x;
            double id_ = 1 / dt;
            vb = (25 * xr - 48 * x[0] + 36 * x[1] - 16 * x[2] + 3 * x[3]) / 12 * id_;
            d3 = (11 * xr - 18 * x[0] + 9 * x[1] - 2 * x[2]) / 6 * id_;
            d1 = (3 * xr - 4 * x[0] + x[1]) / 2 * id_;
            vok = 1;
          }
          for (int a = 0; a < g->no[sy][3]; a++) {
            int j = g->ord[sy][3][a];
            if (pr[j] != 1) continue;
            Ch *c = &C[j];
            double un = lam[BAND(j)] * (g->dsg[sy][j] ? 0.001 : -0.001), p, fa1 = 0, fb1 = 0;
            double *y = c->x, *rr = c->rs;
            int n = c->n, md = vok && n >= 3;
            Vt f;
            if (md) {
              double w0 = nd ? Wp : 0;
              f.d[0] = rr[0] * 30;
              f.d[1] = rr[1] * 30;
              f.d[2] = rr[2] * 30;
              f.d[3] = n > 5 ? (rr[0] + rr[1] + rr[2] + rr[3] + rr[4] + rr[5]) * 5 : rr[0] * 30;
              f.d[4] = w0 * 30;
              for (int q = 0; q < 3; q++) f.d[5 + q] = q < nq ? lim5(ds[q] - w0) * 30 : 0;
              f.d[8] = (d3 - vb) * 30;
              f.d[9] = (d1 - vb) * 30;
              double z = 3 * y[0] - 3 * y[1] + y[2] - vb - w0;
              f.d[10] = dabs(z) > 5 ? 0 : z * 30;
              f.d[11] = nq > 3 ? lim5(ds[3] - w0) * 30 : 0;
              PICK(4);
              need_rls(g, c, 4, sy, j, NF);
              p = vb + fpred(g, c, &f, nq ? dsum / nq : 0, &fa1, &fb1) / 30;
            } else if (n >= (nq ? 6 : 2)) { /* no usable phase: extrapolate the Doppler itself */
              double w0 = nd ? Wp : 0;
              for (int q = 0; q < 4; q++) f.d[q] = n > q + 1 ? (y[q] - y[q + 1]) * 5 : 0;
              f.d[4] = n > 4 ? ((y[0] + y[1] + y[2] + y[3]) * 0.25 - y[0]) * 5 : 0;
              f.d[5] = nq ? (ds[0]) * 5 : 0;
              f.d[6] = w0;
              f.d[7] = nq > 1 ? ds[1] * 5 : 0;
              f.d[8] = f.d[9] = f.d[10] = f.d[11] = 0;
              need_rls(g, c, 5, sy, j, 8);
              p = y[0] + fpred(g, c, &f, 0, &fa1, &fb1) / 5;
            } else if (nq) p = C[dj].x[0];
            else if (n == 1) p = y[0];
            else p = st->rate;
            i64 v = vcode(g, V[j], p / un, c, C_DOP, sy, j, md ? (n < 4 ? 4 : n) : n, SNRB(j), nq ? zlog(&C[dj]) : 0);
            V[j] = v;
            double x = v * un;
            if (md) {
              fupd(g, c, 4, sy, j, &f, (x - vb) * 30, fa1, fb1, 0.06);
              dsum += c->er;
            } else if (n >= (nq > 0 ? 6 : 2)) fupd(g, c, 5, sy, j, &f, (x - y[0]) * 5, fa1, fb1, 0.1);
            double e = vok ? x - vb : n >= 1 ? x - y[0] : 0;
            if (!vok) e = lim5(e);
            for (int q = 5; q > 0; q--) rr[q] = rr[q - 1];
            rr[0] = e;
            push(y, x);
            ds[nq] = e;
            dj = j;
            nq++;
            c->ke = k;
            c->n++;
            if (nq == 1 && md) {
              double s = c->slow * un;
              Wp = cm_add(&qW, x - vb, 1 / (s * s + 1e-6));
              nd++;
            }
          }
          if (ref < 0 && nq) {
            const Ch *c = &C[dj];
            dR = (c->n > 1 ? (c->x[0] + c->x[1]) * 0.5 : c->x[0]) * dt - T + J;
          }
        }
      if (nq && !vok) st->rate = C[dj].x[0];
      if (ref >= 0) {
        if (cr->n >= 1 && !slip) st->rate = (dxr + T - J) / dt;
        if (slip) cr->n = 0;
        double ox = cr->x[0];
        (void)ox;
        push(cr->x, xr);
        cr->n++;
        cr->ke = k;
        for (int q = 0; q < np; q++) {
          Ch *c = &C[pp[q]];
          if (ms[q]) c->n = 0;
          push(c->x, xs[q]);
          c->n++;
          c->ke = k;
        }
      }
      if (okI) st->dI = dI;
      else st->dI *= 0.9;
    }
    double W = nd ? Wp : 0;
    cm_end(&qW);
    for (int a = 0; a < ns; a++) {
      int id = cur[a], sy = id / MPRN;
      Ch *C = g->C[id];
      for (int b = 0; b < g->no[sy][3]; b++) {
        Ch *c = &C[g->ord[sy][3][b]];
        if (c->ke == k) c->rs[0] = lim5(c->rs[0] - W);
      }
      if (T != 0)
        for (int b = 0; b < g->no[sy][1]; b++) {
          Ch *c = &C[g->ord[sy][1][b]];
          if (c->ke == k)
            for (int m = 0; m < HX; m++) c->x[m] += (T - J) * ((m - 1) * (m - 2) * 0.5) + J;
        }
    }
  }
  zfree(TR);
  zfree(K);
  zfree(fr);
}

/* ---------- container ---------- */
static u32 CT[8][256];
static u32 crc32c(const u8 *p, size_t n) {
  if (!CT[0][1])
    for (int i = 0; i < 256; i++) {
      u32 c = i;
      for (int k = 0; k < 8; k++) c = c & 1 ? (c >> 1) ^ 0x82F63B78u : c >> 1;
      CT[0][i] = c;
      for (int k = 1; k < 8; k++) CT[k][i] = 0;
    }
  if (!CT[1][1])
    for (int k = 1; k < 8; k++)
      for (int i = 0; i < 256; i++) CT[k][i] = (CT[k - 1][i] >> 8) ^ CT[0][CT[k - 1][i] & 255];
  u32 c = ~0u;
  while (n >= 8) {
    u32 a, b;
    memcpy(&a, p, 4);
    memcpy(&b, p + 4, 4);
    a ^= c;
    c = CT[7][a & 255] ^ CT[6][a >> 8 & 255] ^ CT[5][a >> 16 & 255] ^ CT[4][a >> 24] ^ CT[3][b & 255] ^
        CT[2][b >> 8 & 255] ^ CT[1][b >> 16 & 255] ^ CT[0][b >> 24];
    p += 8;
    n -= 8;
  }
  while (n--) c = CT[0][(c ^ *p++) & 255] ^ (c >> 8);
  return ~c;
}
static Gz *gz_new(int enc, int level) {
  Gz *g = calloc(1, sizeof(Gz));
  g->enc = enc;
  g->level = level;
  g->bm = calloc(NBM, sizeof(Bm));
  g->tab = calloc(NTAB, sizeof(Tab));
  g->sw = zalloc(6 * sizeof *g->sw);
  tables();
  return g;
}
static void gz_free(Gz *g) {
  free(g->hdr);
  free(g->E);
  free(g->rs);
  free(g->ro);
  free(g->V);
  free(g->PR);
  free(g->LI);
  free(g->SI);
  free(g->txt);
  free(g->bm);
  free(g->tab);
  for (int i = 0; i < NSATS; i++)
    if (g->C[i]) {
      zfree(g->C[i]->rx);
      zfree(g->C[i]);
    }
  zfree(g->sw);
  free(g->O);
  if (g->enc) free(g->rc.b);
  free(g);
}
static const char PRIMER[] = "     3.04           OBSERVATION DATA    M: MIXED            RINEX VERSION / TYPE\n"
                             "     3.05           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE\n"
                             "sbf2rin-13.4.5      IGN                 20240101 000000 UTC PGM / RUN BY / DATE\n"
                             "                                                            COMMENT\n"
                             "ABCD                                                        MARKER NAME\n"
                             "10001M001                                                   MARKER NUMBER\n"
                             "GEODETIC                                                    MARKER TYPE\n"
                             "AUTOMATIC           IGS                                     OBSERVER / AGENCY\n"
                             "3001234             SEPT POLARX5        5.5.0               REC # / TYPE / VERS\n"
                             "1234567             TRIMBLE NETR9       5.45                REC # / TYPE / VERS\n"
                             "1234567             LEICA GR50          4.31                REC # / TYPE / VERS\n"
                             "1234567             JAVAD TRE_3         3.7.9               REC # / TYPE / VERS\n"
                             "725001              LEIAR25.R4      LEIT                    ANT # / TYPE\n"
                             "725001              TRM59800.00     NONE                    ANT # / TYPE\n"
                             "  4000000.0000   300000.0000  4900000.0000                  APPROX POSITION XYZ\n"
                             "        0.0000        0.0000        0.0000                  ANTENNA: DELTA H/E/N\n"
                             "G   16 C1C L1C D1C S1C C2W L2W D2W S2W C2L L2L D2L S2L C5Q  SYS / # / OBS TYPES\n"
                             "       L5Q D5Q S5Q                                          SYS / # / OBS TYPES\n"
                             "R   12 C1C L1C D1C S1C C1P L1P D1P S1P C2C L2C D2C S2C      SYS / # / OBS TYPES\n"
                             "E   20 C1C L1C D1C S1C C5Q L5Q D5Q S5Q C7Q L7Q D7Q S7Q C8Q  SYS / # / OBS TYPES\n"
                             "       L8Q D8Q S8Q C6C L6C D6C S6C                          SYS / # / OBS TYPES\n"
                             "C   16 C2I L2I D2I S2I C7I L7I D7I S7I C6I L6I D6I S6I C1P  SYS / # / OBS TYPES\n"
                             "       L1P D1P S1P C5P L5P D5P S5P                          SYS / # / OBS TYPES\n"
                             "J   12 C1C L1C D1C S1C C2L L2L D2L S2L C5Q L5Q D5Q S5Q      SYS / # / OBS TYPES\n"
                             "S    4 C1C L1C D1C S1C                                      SYS / # / OBS TYPES\n"
                             "I    4 C5A L5A D5A S5A                                      SYS / # / OBS TYPES\n"
                             "G    8 C1C L1C C2W L2W C2X L2X C5X L5X                      SYS / # / OBS TYPES\n"
                             "SEPTENTRIO RECEIVERS OUTPUT ALIGNED CARRIER PHASES.         COMMENT\n"
                             "NO FURTHER PHASE SHIFT APPLIED IN THE RINEX ENCODER.        COMMENT\n"
                             "G L1C                                                       SYS / PHASE SHIFT\n"
                             "G L2W                                                       SYS / PHASE SHIFT\n"
                             "G L2L  0.00000                                              SYS / PHASE SHIFT\n"
                             "E L5Q  0.00000                                              SYS / PHASE SHIFT\n"
                             "R L1P  0.25000                                              SYS / PHASE SHIFT\n"
                             "DBHZ                                                        SIGNAL STRENGTH UNIT\n"
                             "     1                                                      RCV CLOCK OFFS APPL\n"
                             "    30.000                                                  INTERVAL\n"
                             "     1.000                                                  INTERVAL\n"
                             "  2024     1     1     0     0    0.0000000     GPS         TIME OF FIRST OBS\n"
                             "  2024     1     1    23    59   30.0000000     GPS         TIME OF LAST OBS\n"
                             "     0                                                      # OF SATELLITES\n"
                             " C1C    0.000 C1P    0.000 C2C    0.000 C2P    0.000        GLONASS COD/PHS/BIS\n"
                             " 24 R01  1 R02 -4 R03  5 R04  6 R05  1 R06 -4 R07  5 R08  6 GLONASS SLOT / FRQ #\n"
                             "    R09 -2 R10 -7 R11  0 R12 -1 R13 -2 R14 -7 R15  0 R16 -1 GLONASS SLOT / FRQ #\n"
                             "    R17  4 R18 -3 R19  3 R20  2 R21  4 R22 -3 R23  3 R24  2 GLONASS SLOT / FRQ #\n"
                             "    18    18  2185     7                                    LEAP SECONDS\n"
                             "                                                            END OF HEADER\n";
static void text_open(Txt *T) {
  T->t = malloc(5 * (1 << 18) * 2);
  for (int i = 0; i < 5 * (1 << 18); i++) T->t[i] = 32768;
  for (int i = 0; i < 256; i++)
    for (int k = 0; k < 5; k++) T->w[i][k] = 0.3;
}
static void wr(u8 *b, u64 v, int n) {
  for (int i = 0; i < n; i++) b[i] = (u8)(v >> (8 * i));
}
static u64 rd(const u8 *b, int n) {
  u64 v = 0;
  for (int i = 0; i < n; i++) v |= (u64)b[i] << (8 * i);
  return v;
}
/* file header: "RNXZ", format version (high 4 bits) and level (low 4 bits), size of the original (7 bytes),
 * CRC-32C of the original, CRC-32C of the coded data */
#define HL     20
#define FMTVER 2
static u8 *rnxz_enc(const char *in, size_t n, int level, size_t *m) {
  Gz *g = gz_new(1, level);
  g->in = in;
  g->nin = n;
  const char *q = 0;
  for (size_t i = 60; i + 13 <= n && i < 4000000; i++)
    if (in[i] == 'E' && !memcmp(in + i, "END OF HEADER", 13)) {
      q = in + i;
      break;
    }
  if (!q) bad(g, "no RINEX header found");
  q = memchr(q, '\n', in + n - q);
  g->nh = q ? (int)(q + 1 - in) : (int)n;
  g->hdr = malloc(g->nh + 1);
  memcpy(g->hdr, in, g->nh);
  header(g);
  g->sty = 0;
  parse(g);
  emit(g, 60);
  int best = score(g), all = 0;
  for (size_t i = 0; i < g->on; i++) all += g->O[i] == '\n';
  for (int b = 0; b < 8 && best < all; b++) {
    g->sty ^= 1u << b;
    emit(g, 60);
    int s = score(g);
    if (s > best) best = s;
    else g->sty ^= 1u << b;
  }

  findgrid(g);
  rc_ienc(&g->rc);
  RC *r = &g->rc;
  aint(r, g->bm, 1, g->nh);
  aint(r, g->bm, 2, g->nE);
  aint(r, g->bm, 3, g->sty);
  Txt T;
  text_open(&T);
  {
    char *z = strdup(PRIMER);
    txcode(r, &T, z, (int)sizeof PRIMER - 1, 0);
    free(z);
  }
  txcode(r, &T, g->hdr, g->nh, 1);
  gridcode(g);
  model(g, &T);
  free(T.t);
  emit(g, 1 << 30);
  fixlines(g, in + g->nh, n - g->nh, 0);
  rc_flush(r);
  size_t c = r->p;
  u8 *o = malloc(c + HL);
  memcpy(o, "RNXZ", 4);
  o[4] = (u8)(FMTVER << 4 | level);
  wr(o + 5, n, 7);
  wr(o + 12, crc32c((const u8 *)in, n), 4);
  wr(o + 16, crc32c(r->b, c), 4);
  memcpy(o + HL, r->b, c);
  *m = c + HL;
  gz_free(g);
  return o;
}
static char *rnxz_dec(const u8 *b, size_t m, size_t *n) {
  if (m < HL || memcmp(b, "RNXZ", 4)) {
    fprintf(stderr, "rnxz: not an rnxz file\n");
    return 0;
  }
  if (b[4] >> 4 != FMTVER) {
    fprintf(stderr, "rnxz: format version %d is not supported by this program\n", b[4] >> 4);
    return 0;
  }
  if (crc32c(b + HL, m - HL) != rd(b + 16, 4)) {
    fprintf(stderr, "rnxz: file is damaged (checksum)\n");
    return 0;
  }
  Gz *g = gz_new(0, b[4] & 15);
  rc_idec(&g->rc, b + HL, m - HL);
  RC *r = &g->rc;
  g->nin = rd(b + 5, 7);
  g->nh = (int)lim(aint(r, g->bm, 1, 0), 0, (i64)g->nin);
  int ne = (int)lim(aint(r, g->bm, 2, 0), 0, (i64)g->nin);
  g->sty = (u32)lim(aint(r, g->bm, 3, 0), 0, 511);
  g->hdr = calloc(g->nh + 1, 1);
  Txt T;
  text_open(&T);
  {
    char *z = strdup(PRIMER);
    txcode(r, &T, z, (int)sizeof PRIMER - 1, 0);
    free(z);
  }
  txcode(r, &T, g->hdr, g->nh, 1);
  header(g);
  gridcode(g);
  for (int i = 0; i < ne; i++) add_ep(g);
  model(g, &T);
  free(T.t);
  emit(g, 1 << 30);
  Buf z = {0, 0, 0};
  bput(&z, g->hdr, g->nh);
  if (fixlines(g, 0, 0, &z)) {
    z.c = g->nh + g->on;
    z.p = realloc(z.p, z.c + 1);
    memcpy(z.p + g->nh, g->O, g->on);
    z.n = z.c;
  }
  gz_free(g);
  if (z.n != rd(b + 5, 7) || crc32c((u8 *)z.p, z.n) != rd(b + 12, 4)) {
    fprintf(stderr, "rnxz: restored data do not match the checksum\n");
    free(z.p);
    return 0;
  }
  *n = z.n;
  return z.p;
}
static double now(void) {
#ifdef _WIN32
  return (double)clock() / CLOCKS_PER_SEC;
#else
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
#endif
}
static char *slurp(const char *fn, size_t *n) {
  FILE *f = strcmp(fn, "-") ? fopen(fn, "rb") : stdin;
  size_t c = 1 << 20, k = 0, r;
  char *d = f ? malloc(c + 1) : 0;
  while (d && (r = fread(d + k, 1, c - k, f)) > 0) {
    k += r;
    if (k == c) {
      char *e = realloc(d, 2 * c + 1);
      if (!e) free(d);
      d = e;
      c *= 2;
    }
  }
  if (d && ferror(f)) {
    free(d);
    d = 0;
  }
  if (f && f != stdin) fclose(f);
  if (!d) {
    fprintf(stderr, "rnxz: cannot read %s\n", fn);
    return 0;
  }
  *n = k;
  d[k] = 0;
  return d;
}
static int usage(FILE *f) {
  fprintf(f, "rnxz " RNXZ_VERSION ", lossless compression of RINEX observation files\n\n"
             "  rnxz c [-1|-2] in.rnx out.rnxz   compress (-1 fast, default; -2 strongest)\n"
             "  rnxz d in.rnxz out.rnx           decompress\n"
             "  rnxz b [-1|-2] files...          round trip test in memory: size, time, comparison\n"
             "  rnxz --help | --version\n\n"
             "\"-\" as a file name means standard input or standard output.\n");
  return f == stdout ? 0 : 1;
}
/* exit codes: 0 success, 1 wrong usage or file cannot be read or written, 2 input is not valid, 3 verification failed */
int main(int ac, char **av) {
  int lev = 1, a = 2;
  if (ac > 1 && (!strcmp(av[1], "-h") || !strcmp(av[1], "--help"))) return usage(stdout);
  if (ac > 1 && (!strcmp(av[1], "-V") || !strcmp(av[1], "--version"))) {
    printf("rnxz " RNXZ_VERSION " (file format version %d)\n", FMTVER);
    return 0;
  }
  char cmd = ac > 1 && av[1][0] && !av[1][1] ? av[1][0] : 0;
  if (cmd != 'c' && cmd != 'd' && cmd != 'b') return usage(stderr);
  for (; a < ac && av[a][0] == '-' && av[a][1]; a++) {
    if (cmd == 'd' || strlen(av[a]) != 2 || (av[a][1] != '1' && av[a][1] != '2')) {
      fprintf(stderr, "rnxz: unknown option %s\n", av[a]);
      return 1;
    }
    lev = av[a][1] - '0';
  }
  if (cmd == 'b' ? a >= ac : ac - a != 2) return usage(stderr);
#ifdef _WIN32
  _setmode(_fileno(stdin), _O_BINARY);
  if (cmd != 'b') _setmode(_fileno(stdout), _O_BINARY);
#endif
  if (cmd == 'b') {
    size_t T0 = 0, T1 = 0;
    int err = 0;
    for (; a < ac; a++) {
      size_t n, m, k = 0;
      char *d = slurp(av[a], &n);
      if (!d) return 1;
      double t0 = now();
      u8 *o = rnxz_enc(d, n, lev, &m);
      double t1 = now();
      char *z = rnxz_dec(o, m, &k);
      double t2 = now();
      int ok = z && k == n && !memcmp(z, d, n);
      const char *nm = strrchr(av[a], '/');
      printf("%-40s %10zu -> %9zu bytes  compress %.2f s  decompress %.2f s  %s\n", nm ? nm + 1 : av[a], n, m, t1 - t0,
             t2 - t1, ok ? "identical" : "DIFFERENT");
      fflush(stdout);
      if (!ok) err = 3;
      T0 += n;
      T1 += m;
      free(d);
      free(o);
      free(z);
    }
    printf("%-40s %10zu -> %9zu bytes\n", "total", T0, T1);
    return err;
  }
  size_t n, m, w;
  char *d = slurp(av[a], &n);
  if (!d) return 1;
  const char *o;
  if (cmd == 'c') {
    u8 *z = rnxz_enc(d, n, lev, &m);
    size_t k = 0;
    char *y = rnxz_dec(z, m, &k);
    if (!y || k != n || memcmp(y, d, n)) {
      fprintf(stderr, "rnxz: verification failed, nothing was written\n");
      return 3;
    }
    o = (char *)z;
    w = m;
  } else {
    o = rnxz_dec((u8 *)d, n, &w);
    if (!o) return 2;
  }
  const char *on = av[a + 1];
  int so = !strcmp(on, "-");
  FILE *f = so ? stdout : fopen(on, "wb");
  int ok = f && fwrite(o, 1, w, f) == w;
  if (f && fclose(f)) ok = 0;
  if (!ok) {
    fprintf(stderr, "rnxz: cannot write %s\n", on);
    if (f && !so) remove(on);
    return 1;
  }
  return 0;
}
