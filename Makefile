CC      ?= cc
CFLAGS  ?= -O2
WARN     = -std=c99 -Wall -Wextra -Wpedantic
LDLIBS   = -lm

immanc: src/immanc.c
	$(CC) $(WARN) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

# test-only build reproducing release 5.0's critical value and tie handling (regression tests)
immanc-release5: src/immanc.c
	$(CC) $(WARN) $(CFLAGS) -DIMMANC_RELEASE5 -o $@ $< $(LDLIBS)

asan: src/immanc.c
	$(CC) $(WARN) -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -o immanc-asan $< $(LDLIBS)

test: immanc
	tests/run_tests.sh ./immanc

clean:
	rm -rf immanc immanc-release5 immanc-asan immanc-asan.dSYM

.PHONY: test clean asan
