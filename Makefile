# rnxz: build, test and install
#   make            build the program ./rnxz
#   make test       run all checks on the example files
#   make install    copy the program to $(PREFIX)/bin
#   make CFLAGS=-O3 build a program that also runs on other processors of the same type

PREFIX ?= /usr/local
ifneq ($(OS),Windows_NT)
NATIVE := $(shell $(CC) -march=native -E -x c /dev/null >/dev/null 2>&1 && echo -march=native)
endif
CFLAGS ?= -O3 $(NATIVE)

rnxz: src/rnxz.c
	$(CC) $(CFLAGS) -o $@ src/rnxz.c -lm

test: rnxz
	sh tests/run_tests.sh ./rnxz

install: rnxz
	mkdir -p $(DESTDIR)$(PREFIX)/bin
	cp rnxz $(DESTDIR)$(PREFIX)/bin/rnxz

clean:
	rm -f rnxz rnxz.exe

.PHONY: test install clean
