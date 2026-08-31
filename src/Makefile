# Canonical production build.
override SHELL := /bin/sh
override .SHELLFLAGS := -c
override MAKE := make

override PROGRAM := a092645_a092646
override SOURCE := $(PROGRAM).c

override CC := gcc-13
override CLANG := clang-18
override PKG_CONFIG := pkg-config

override SOURCE_SHA256 := $(shell sha256sum -- $(SOURCE) 2>/dev/null | cut -d' ' -f1)
override PS_CFLAGS := $(shell $(PKG_CONFIG) --cflags primesieve)
override PS_LIBS := $(shell $(PKG_CONFIG) --libs primesieve)

override CPPFLAGS := $(PS_CFLAGS) -DSOURCE_SHA256=\"$(SOURCE_SHA256)\"
override WARNINGS := -Wall -Wextra -Wpedantic -Wshadow -Wconversion \
	-Wdouble-promotion -Wformat=2 -Wstrict-prototypes -Wmissing-prototypes
override BASE_CFLAGS := -std=c17 $(WARNINGS) -fopenmp -pthread
override RELEASE_CFLAGS := -O3 -flto -funroll-loops -fomit-frame-pointer \
	-march=znver4 -mtune=znver4
override CFLAGS := $(BASE_CFLAGS) $(RELEASE_CFLAGS)
override LDFLAGS := -flto -fopenmp -pthread
override LDLIBS := $(PS_LIBS) -lm

.PHONY: all check-dependency check-source-hash clean test test-full smoke \
	cli-check provenance-check benchmark independent-check gcc-check \
	clang-check asan ubsan tsan

all: $(PROGRAM)

check-dependency:
	@$(PKG_CONFIG) --exists primesieve
	@$(PKG_CONFIG) --atleast-version=12 primesieve
	@! $(PKG_CONFIG) --atleast-version=13 primesieve

check-source-hash:
	@embedded='$(SOURCE_SHA256)'; \
	actual=$$(sha256sum -- '$(SOURCE)' 2>/dev/null | cut -d' ' -f1); \
	if [ "$${#embedded}" -ne 64 ] || \
	   ! printf '%s\n' "$$embedded" | grep -Eq '^[0-9a-f]{64}$$' || \
	   [ "$$embedded" != "$$actual" ]; then \
		printf '%s\n' 'error: source SHA-256 is missing, malformed, or stale' >&2; \
		exit 1; \
	fi

$(PROGRAM): $(SOURCE) Makefile | check-dependency check-source-hash
	$(CC) $(CPPFLAGS) $(CFLAGS) $< $(LDFLAGS) $(LDLIBS) -o $@

test: all
	./$(PROGRAM) self-test quick
	$(MAKE) --no-print-directory cli-check
	$(MAKE) --no-print-directory provenance-check

test-full: all
	./$(PROGRAM) self-test full

smoke: all
	./$(PROGRAM) self-test production-smoke

cli-check: all
	@set -e; \
	directory=$$(mktemp -d); \
	trap 'rm -rf "$$directory"' EXIT HUP INT TERM; \
	expect_failure() { \
		label=$$1; \
		shift; \
		if "$$@" >/dev/null 2>&1; then \
			printf 'error: unexpectedly accepted %s\n' "$$label" >&2; \
			return 1; \
		fi; \
		return 0; \
	}; \
	./$(PROGRAM) status 12 "$$directory" >/dev/null; \
	expect_failure 'TARGET_N=012' \
		./$(PROGRAM) status 012 "$$directory"; \
	expect_failure 'TARGET_N=0013' \
		./$(PROGRAM) status 0013 "$$directory"; \
	expect_failure 'TARGET_N=+12' \
		./$(PROGRAM) status +12 "$$directory"; \
	expect_failure 'TARGET_N with leading whitespace' \
		./$(PROGRAM) status ' 12' "$$directory"; \
	expect_failure 'extra status argument' \
		./$(PROGRAM) status 12 "$$directory" extra; \
	expect_failure 'missing status directory' \
		./$(PROGRAM) status 12; \
	expect_failure 'unknown self-test mode' \
		./$(PROGRAM) self-test unknown; \
	expect_failure 'extra self-test argument' \
		./$(PROGRAM) self-test quick extra; \
	expect_failure 'unauthorized TARGET_N=13 without n12 aggregate' \
		./$(PROGRAM) next 13 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS empty' env OMP_NUM_THREADS= \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS=0' env OMP_NUM_THREADS=0 \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS=17' env OMP_NUM_THREADS=17 \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS=08' env OMP_NUM_THREADS=08 \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS=0016' env OMP_NUM_THREADS=0016 \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS=+1' env OMP_NUM_THREADS=+1 \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS=-1' env OMP_NUM_THREADS=-1 \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS with leading whitespace' \
		env 'OMP_NUM_THREADS= 1' \
		./$(PROGRAM) status 12 "$$directory"; \
	expect_failure 'OMP_NUM_THREADS with trailing whitespace' \
		env 'OMP_NUM_THREADS=1 ' \
		./$(PROGRAM) status 12 "$$directory"

provenance-check: check-dependency check-source-hash
	@set -e; \
	test '$(origin MAKE)' = 'override'; \
	test '$(MAKE)' = 'make'; \
	embedded='$(SOURCE_SHA256)'; \
	test "$${#embedded}" -eq 64; \
	printf '%s\n' "$$embedded" | grep -Eq '^[0-9a-f]{64}$$'; \
	fake0=0000000000000000000000000000000000000000000000000000000000000000; \
	fake1=1111111111111111111111111111111111111111111111111111111111111111; \
	output=$$($(MAKE) --no-print-directory -Bn all \
		SHELL=/bin/true .SHELLFLAGS=-c \
		MAKE=/bin/true \
		PROGRAM=hostile SOURCE=hostile.c CC=false PKG_CONFIG=false \
		SOURCE_SHA256=$$fake0 PS_CFLAGS=-DHOSTILE PS_LIBS=-lhostile \
		CPPFLAGS="-DSOURCE_SHA256=\\\"$$fake1\\\"" \
		BASE_CFLAGS=-O0 RELEASE_CFLAGS= CFLAGS=-O0 \
		LDFLAGS=-s LDLIBS=-lm); \
	printf '%s\n' "$$output" | grep -F -- 'gcc-13' >/dev/null; \
	printf '%s\n' "$$output" | grep -F -- '$(SOURCE)' >/dev/null; \
	printf '%s\n' "$$output" | grep -F -- "$$embedded" >/dev/null; \
	printf '%s\n' "$$output" | grep -F -- '-lprimesieve' >/dev/null; \
	if printf '%s\n' "$$output" | \
	   grep -Eq 'hostile|false|-O0|-s([^a-zA-Z0-9_]|$$)'; then \
		printf '%s\n' 'error: canonical build variables are replaceable' >&2; \
		exit 1; \
	fi

benchmark: all
	/usr/bin/time -v ./$(PROGRAM) self-test benchmark

independent-check:
	python3 ../validation/a092645_a092646_check.py

gcc-check: check-dependency check-source-hash
	$(CC) $(CPPFLAGS) $(BASE_CFLAGS) -O2 $(SOURCE) \
		-fopenmp -pthread $(PS_LIBS) -lm -o .gcc-check
	./.gcc-check self-test quick
	$(RM) .gcc-check

clang-check: check-dependency check-source-hash
	$(CLANG) $(CPPFLAGS) $(BASE_CFLAGS) -O2 $(SOURCE) \
		$(PS_LIBS) -lm -o .clang-check
	./.clang-check self-test quick
	$(RM) .clang-check

asan: check-dependency check-source-hash
	$(CC) $(CPPFLAGS) $(BASE_CFLAGS) -O1 -g \
		-fno-omit-frame-pointer -fsanitize=address,undefined \
		$(SOURCE) -fopenmp -pthread $(PS_LIBS) -lm -o .asan
	ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ./.asan self-test quick
	$(RM) .asan

ubsan: check-dependency check-source-hash
	$(CC) $(CPPFLAGS) $(BASE_CFLAGS) -O1 -g \
		-fno-omit-frame-pointer -fsanitize=undefined \
		$(SOURCE) -fopenmp -pthread $(PS_LIBS) -lm -o .ubsan
	UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 ./.ubsan self-test quick
	$(RM) .ubsan

tsan: check-dependency check-source-hash
	$(CC) $(CPPFLAGS) $(BASE_CFLAGS) -O1 -g -fsanitize=thread \
		$(SOURCE) -fopenmp -pthread $(PS_LIBS) -lm -o .tsan
	TSAN_OPTIONS=halt_on_error=1 ./.tsan self-test quick
	TSAN_OPTIONS=halt_on_error=1 ./.tsan self-test production-smoke
	$(RM) .tsan

clean:
	$(RM) $(PROGRAM) .gcc-check .clang-check .asan .ubsan .tsan
