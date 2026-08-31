#define _POSIX_C_SOURCE 200809L

/*
 * Joint production program for OEIS A092645 and A092646.
 *
 * For each ordered six-prime window (p0,...,p5), this program counts
 * residues (3,1,1,1,1,3) and (1,3,3,3,3,1) modulo 4.  Ownership is by
 * p4: a unit [L,R) owns the window exactly when L <= p4 < R.
 *
 * Production targets are deliberately closed to exponents 12 and 13.
 * Target 12 is the currently planned campaign; target 13 is only technical
 * headroom and is not authorized for execution by this source.
 *
 * Build only with src/Makefile.  libprimesieve must be version 12.x.
 */

#include <primesieve.h>

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <limits.h>
#include <omp.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include <unistd.h>

#ifndef SOURCE_SHA256
#error "Build with src/Makefile so SOURCE_SHA256 is recorded"
#endif

#ifndef PATH_MAX
#define PATH_MAX 4096
#endif

#define PROGRAM_NAME "a092645_a092646"
#define SCHEMA_NAME "A092645-A092646"
#define AGG_SCHEMA_NAME "A092645-A092646-aggregate"
#define MIN_TARGET_N 12U
#define MAX_TARGET_N 13U
#define UNIT_WIDTH UINT64_C(10000000000)
#define GROUP_UNITS 90U
#define MAX_UNITS 900U
#define MAX_GROUPS 10U
#define MAX_THREADS 16
#define HEARTBEAT_SECONDS 45U
#define PROGRESS_STRIDE UINT64_C(1048576)
#define LINE_CAP 1024U
#define HASH_HEX_LEN 64U

_Static_assert(sizeof(SOURCE_SHA256) == HASH_HEX_LEN + 1U,
               "SOURCE_SHA256 must contain exactly 64 characters");

#if defined(__clang__)
#define COMPILER_FAMILY "clang"
#elif defined(__GNUC__)
#define COMPILER_FAMILY "gcc"
#else
#define COMPILER_FAMILY "unknown"
#endif

#ifdef _OPENMP
#define OPENMP_VALUE _OPENMP
#else
#error "OpenMP is required"
#endif

_Static_assert(sizeof(uint64_t) == 8U, "uint64_t must have 64 bits");
_Static_assert(MAX_UNITS == 900U, "technical-cap unit ledger changed");
_Static_assert(MAX_GROUPS == 10U, "artifact budget changed");

typedef struct {
    uint32_t state[8];
    uint64_t bit_count;
    uint8_t block[64];
    size_t block_len;
} Sha256;

typedef struct {
    bool complete;
    uint32_t unit_id;
    uint64_t low;
    uint64_t high;
    uint64_t delta645;
    uint64_t delta646;
    uint64_t primes_examined;
    uint64_t anchors_owned;
    bool first_valid;
    uint64_t first_prime;
    bool last_valid;
    uint64_t last_prime;
    uint64_t elapsed_ns;
} UnitResult;

typedef struct {
    unsigned target_n;
    uint32_t group_id;
    uint32_t group_count;
    uint32_t unit_first;
    uint32_t unit_count;
    uint32_t unit_total;
    bool present[GROUP_UNITS];
    UnitResult rows[GROUP_UNITS];
} GroupState;

typedef struct {
    unsigned target_n;
    uint32_t unit_total;
    uint64_t low;
    uint64_t high;
    uint64_t delta645;
    uint64_t delta646;
    uint64_t primes_examined;
    uint64_t anchors_owned;
    uint64_t baseline645;
    uint64_t baseline646;
    uint64_t total645;
    uint64_t total646;
    uint64_t difference;
} Aggregate;

typedef struct {
    _Alignas(64) _Atomic uint64_t primes;
    _Atomic uint64_t anchors;
    _Atomic uint64_t unit_id;
    unsigned char padding[64U - (3U * sizeof(_Atomic uint64_t))];
} ProgressSlot;

_Static_assert(sizeof(_Atomic uint64_t) == 8U,
               "64-bit atomics required for progress slots");
_Static_assert(sizeof(ProgressSlot) == 64U,
               "progress slots must occupy one cache line");
_Static_assert(_Alignof(ProgressSlot) == 64U,
               "progress slots must be cache-line aligned");

typedef struct {
    _Atomic bool stop;
    _Atomic uint32_t completed;
    _Atomic uint64_t durable645;
    _Atomic uint64_t durable646;
    _Atomic uint64_t durable_primes;
    _Atomic uint64_t frontier;
    ProgressSlot *slots;
    int slot_count;
    unsigned target_n;
    uint32_t group_id;
    uint32_t group_total;
    uint64_t started_ns;
} Heartbeat;

typedef struct {
    uint64_t delta645;
    uint64_t delta646;
    uint64_t primes;
    uint64_t anchors;
} CountTotals;

static const uint64_t known645[12] = {
    UINT64_C(0), UINT64_C(0), UINT64_C(0), UINT64_C(2),
    UINT64_C(10), UINT64_C(124), UINT64_C(1047), UINT64_C(8756),
    UINT64_C(78845), UINT64_C(703152), UINT64_C(6387276),
    UINT64_C(58448789)
};

static const uint64_t known646[12] = {
    UINT64_C(0), UINT64_C(0), UINT64_C(0), UINT64_C(1),
    UINT64_C(15), UINT64_C(111), UINT64_C(1013), UINT64_C(8963),
    UINT64_C(78496), UINT64_C(703783), UINT64_C(6388533),
    UINT64_C(58446494)
};

static uint32_t rotr32(uint32_t value, unsigned shift)
{
    return (value >> shift) | (value << (32U - shift));
}

static void sha256_transform(Sha256 *ctx, const uint8_t block[64])
{
    static const uint32_t constants[64] = {
        UINT32_C(0x428a2f98), UINT32_C(0x71374491),
        UINT32_C(0xb5c0fbcf), UINT32_C(0xe9b5dba5),
        UINT32_C(0x3956c25b), UINT32_C(0x59f111f1),
        UINT32_C(0x923f82a4), UINT32_C(0xab1c5ed5),
        UINT32_C(0xd807aa98), UINT32_C(0x12835b01),
        UINT32_C(0x243185be), UINT32_C(0x550c7dc3),
        UINT32_C(0x72be5d74), UINT32_C(0x80deb1fe),
        UINT32_C(0x9bdc06a7), UINT32_C(0xc19bf174),
        UINT32_C(0xe49b69c1), UINT32_C(0xefbe4786),
        UINT32_C(0x0fc19dc6), UINT32_C(0x240ca1cc),
        UINT32_C(0x2de92c6f), UINT32_C(0x4a7484aa),
        UINT32_C(0x5cb0a9dc), UINT32_C(0x76f988da),
        UINT32_C(0x983e5152), UINT32_C(0xa831c66d),
        UINT32_C(0xb00327c8), UINT32_C(0xbf597fc7),
        UINT32_C(0xc6e00bf3), UINT32_C(0xd5a79147),
        UINT32_C(0x06ca6351), UINT32_C(0x14292967),
        UINT32_C(0x27b70a85), UINT32_C(0x2e1b2138),
        UINT32_C(0x4d2c6dfc), UINT32_C(0x53380d13),
        UINT32_C(0x650a7354), UINT32_C(0x766a0abb),
        UINT32_C(0x81c2c92e), UINT32_C(0x92722c85),
        UINT32_C(0xa2bfe8a1), UINT32_C(0xa81a664b),
        UINT32_C(0xc24b8b70), UINT32_C(0xc76c51a3),
        UINT32_C(0xd192e819), UINT32_C(0xd6990624),
        UINT32_C(0xf40e3585), UINT32_C(0x106aa070),
        UINT32_C(0x19a4c116), UINT32_C(0x1e376c08),
        UINT32_C(0x2748774c), UINT32_C(0x34b0bcb5),
        UINT32_C(0x391c0cb3), UINT32_C(0x4ed8aa4a),
        UINT32_C(0x5b9cca4f), UINT32_C(0x682e6ff3),
        UINT32_C(0x748f82ee), UINT32_C(0x78a5636f),
        UINT32_C(0x84c87814), UINT32_C(0x8cc70208),
        UINT32_C(0x90befffa), UINT32_C(0xa4506ceb),
        UINT32_C(0xbef9a3f7), UINT32_C(0xc67178f2)
    };
    uint32_t words[64];
    uint32_t a;
    uint32_t b;
    uint32_t c;
    uint32_t d;
    uint32_t e;
    uint32_t f;
    uint32_t g;
    uint32_t h;

    for (size_t i = 0U; i < 16U; ++i) {
        const size_t j = i * 4U;
        words[i] = ((uint32_t)block[j] << 24U) |
                   ((uint32_t)block[j + 1U] << 16U) |
                   ((uint32_t)block[j + 2U] << 8U) |
                   (uint32_t)block[j + 3U];
    }
    for (size_t i = 16U; i < 64U; ++i) {
        const uint32_t s0 = rotr32(words[i - 15U], 7U) ^
                            rotr32(words[i - 15U], 18U) ^
                            (words[i - 15U] >> 3U);
        const uint32_t s1 = rotr32(words[i - 2U], 17U) ^
                            rotr32(words[i - 2U], 19U) ^
                            (words[i - 2U] >> 10U);
        words[i] = words[i - 16U] + s0 + words[i - 7U] + s1;
    }

    a = ctx->state[0];
    b = ctx->state[1];
    c = ctx->state[2];
    d = ctx->state[3];
    e = ctx->state[4];
    f = ctx->state[5];
    g = ctx->state[6];
    h = ctx->state[7];

    for (size_t i = 0U; i < 64U; ++i) {
        const uint32_t s1 = rotr32(e, 6U) ^ rotr32(e, 11U) ^ rotr32(e, 25U);
        const uint32_t choose = (e & f) ^ ((~e) & g);
        const uint32_t temp1 = h + s1 + choose + constants[i] + words[i];
        const uint32_t s0 = rotr32(a, 2U) ^ rotr32(a, 13U) ^ rotr32(a, 22U);
        const uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
        const uint32_t temp2 = s0 + majority;

        h = g;
        g = f;
        f = e;
        e = d + temp1;
        d = c;
        c = b;
        b = a;
        a = temp1 + temp2;
    }

    ctx->state[0] += a;
    ctx->state[1] += b;
    ctx->state[2] += c;
    ctx->state[3] += d;
    ctx->state[4] += e;
    ctx->state[5] += f;
    ctx->state[6] += g;
    ctx->state[7] += h;
}

static void sha256_init(Sha256 *ctx)
{
    static const uint32_t initial[8] = {
        UINT32_C(0x6a09e667), UINT32_C(0xbb67ae85),
        UINT32_C(0x3c6ef372), UINT32_C(0xa54ff53a),
        UINT32_C(0x510e527f), UINT32_C(0x9b05688c),
        UINT32_C(0x1f83d9ab), UINT32_C(0x5be0cd19)
    };
    memcpy(ctx->state, initial, sizeof(initial));
    ctx->bit_count = UINT64_C(0);
    ctx->block_len = 0U;
}

static void sha256_update(Sha256 *ctx, const uint8_t *data, size_t length)
{
    while (length > 0U) {
        const size_t room = sizeof(ctx->block) - ctx->block_len;
        const size_t take = length < room ? length : room;
        memcpy(ctx->block + ctx->block_len, data, take);
        ctx->block_len += take;
        data += take;
        length -= take;
        ctx->bit_count += (uint64_t)take * UINT64_C(8);
        if (ctx->block_len == sizeof(ctx->block)) {
            sha256_transform(ctx, ctx->block);
            ctx->block_len = 0U;
        }
    }
}

static void sha256_final(Sha256 *ctx, uint8_t digest[32])
{
    ctx->block[ctx->block_len++] = UINT8_C(0x80);
    if (ctx->block_len > 56U) {
        while (ctx->block_len < sizeof(ctx->block)) {
            ctx->block[ctx->block_len++] = UINT8_C(0);
        }
        sha256_transform(ctx, ctx->block);
        ctx->block_len = 0U;
    }
    while (ctx->block_len < 56U) {
        ctx->block[ctx->block_len++] = UINT8_C(0);
    }
    for (size_t i = 0U; i < 8U; ++i) {
        const unsigned shift = (unsigned)((7U - i) * 8U);
        ctx->block[56U + i] = (uint8_t)(ctx->bit_count >> shift);
    }
    sha256_transform(ctx, ctx->block);
    for (size_t i = 0U; i < 8U; ++i) {
        digest[i * 4U] = (uint8_t)(ctx->state[i] >> 24U);
        digest[i * 4U + 1U] = (uint8_t)(ctx->state[i] >> 16U);
        digest[i * 4U + 2U] = (uint8_t)(ctx->state[i] >> 8U);
        digest[i * 4U + 3U] = (uint8_t)ctx->state[i];
    }
}

static void digest_hex(const uint8_t digest[32], char hex[HASH_HEX_LEN + 1U])
{
    static const char digits[] = "0123456789abcdef";
    for (size_t i = 0U; i < 32U; ++i) {
        hex[i * 2U] = digits[digest[i] >> 4U];
        hex[i * 2U + 1U] = digits[digest[i] & UINT8_C(0x0f)];
    }
    hex[HASH_HEX_LEN] = '\0';
}

static int sha256_bytes(const void *data, size_t length,
                        char hex[HASH_HEX_LEN + 1U])
{
    Sha256 ctx;
    uint8_t digest[32];
    sha256_init(&ctx);
    sha256_update(&ctx, (const uint8_t *)data, length);
    sha256_final(&ctx, digest);
    digest_hex(digest, hex);
    return 0;
}

static int sha256_file(const char *path, char hex[HASH_HEX_LEN + 1U])
{
    uint8_t buffer[65536];
    uint8_t digest[32];
    Sha256 ctx;
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) {
        fprintf(stderr, "error: cannot open %s for SHA-256: %s\n",
                path, strerror(errno));
        return -1;
    }
    sha256_init(&ctx);
    for (;;) {
        const ssize_t got = read(fd, buffer, sizeof(buffer));
        if (got < 0) {
            if (errno == EINTR) {
                continue;
            }
            fprintf(stderr, "error: cannot read %s for SHA-256: %s\n",
                    path, strerror(errno));
            (void)close(fd);
            return -1;
        }
        if (got == 0) {
            break;
        }
        sha256_update(&ctx, buffer, (size_t)got);
    }
    if (close(fd) != 0) {
        fprintf(stderr, "error: cannot close %s after SHA-256: %s\n",
                path, strerror(errno));
        return -1;
    }
    sha256_final(&ctx, digest);
    digest_hex(digest, hex);
    return 0;
}

static uint64_t monotonic_ns(void)
{
    struct timespec value;
    uint64_t seconds_ns;
    if (clock_gettime(CLOCK_MONOTONIC, &value) != 0) {
        return UINT64_C(0);
    }
    if ((uint64_t)value.tv_sec > UINT64_MAX / UINT64_C(1000000000)) {
        return UINT64_MAX;
    }
    seconds_ns = (uint64_t)value.tv_sec * UINT64_C(1000000000);
    if ((uint64_t)value.tv_nsec > UINT64_MAX - seconds_ns) {
        return UINT64_MAX;
    }
    return seconds_ns + (uint64_t)value.tv_nsec;
}

static bool checked_add_u64(uint64_t left, uint64_t right, uint64_t *result)
{
    if (right > UINT64_MAX - left) {
        return false;
    }
    *result = left + right;
    return true;
}

static uint64_t pow10_u(unsigned exponent)
{
    static const uint64_t powers[14] = {
        UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000),
        UINT64_C(10000), UINT64_C(100000), UINT64_C(1000000),
        UINT64_C(10000000), UINT64_C(100000000), UINT64_C(1000000000),
        UINT64_C(10000000000), UINT64_C(100000000000),
        UINT64_C(1000000000000), UINT64_C(10000000000000)
    };
    return exponent <= MAX_TARGET_N ? powers[exponent] : UINT64_C(0);
}

static int target_layout(unsigned target_n, uint64_t *low, uint64_t *high,
                         uint32_t *unit_total, uint32_t *group_total)
{
    uint64_t width;
    uint64_t units64;
    if (target_n < MIN_TARGET_N || target_n > MAX_TARGET_N) {
        return -1;
    }
    *low = pow10_u(target_n - 1U);
    *high = pow10_u(target_n);
    width = *high - *low;
    units64 = width / UNIT_WIDTH;
    if ((width % UNIT_WIDTH) != UINT64_C(0)) {
        ++units64;
    }
    if (units64 == UINT64_C(0) || units64 > MAX_UNITS) {
        return -1;
    }
    *unit_total = (uint32_t)units64;
    *group_total = (*unit_total + GROUP_UNITS - 1U) / GROUP_UNITS;
    return *group_total <= MAX_GROUPS ? 0 : -1;
}

static int unit_bounds(unsigned target_n, uint32_t unit_id,
                       uint64_t *low, uint64_t *high)
{
    uint64_t campaign_low;
    uint64_t campaign_high;
    uint64_t offset;
    uint32_t unit_total;
    uint32_t group_total;
    if (target_layout(target_n, &campaign_low, &campaign_high,
                      &unit_total, &group_total) != 0 ||
        unit_id >= unit_total) {
        return -1;
    }
    (void)group_total;
    offset = (uint64_t)unit_id * UNIT_WIDTH;
    if (offset > campaign_high - campaign_low) {
        return -1;
    }
    *low = campaign_low + offset;
    if (UNIT_WIDTH > campaign_high - *low) {
        *high = campaign_high;
    } else {
        *high = *low + UNIT_WIDTH;
    }
    return *low < *high ? 0 : -1;
}

static uint32_t next_ring_index(uint32_t index)
{
    return index == 5U ? 0U : index + 1U;
}

static bool match_645(const uint8_t residues[6], uint32_t head)
{
    static const uint8_t pattern[6] = {3U, 1U, 1U, 1U, 1U, 3U};
    uint32_t index = head;
    for (size_t i = 0U; i < 6U; ++i) {
        if (residues[index] != pattern[i]) {
            return false;
        }
        index = next_ring_index(index);
    }
    return true;
}

static bool match_646(const uint8_t residues[6], uint32_t head)
{
    static const uint8_t pattern[6] = {1U, 3U, 3U, 3U, 3U, 1U};
    uint32_t index = head;
    for (size_t i = 0U; i < 6U; ++i) {
        if (residues[index] != pattern[i]) {
            return false;
        }
        index = next_ring_index(index);
    }
    return true;
}

static int count_unit(uint32_t unit_id, uint64_t low, uint64_t high,
                      ProgressSlot *progress, UnitResult *result)
{
    primesieve_iterator iterator;
    uint64_t start_prime;
    uint64_t primes[6] = {0U, 0U, 0U, 0U, 0U, 0U};
    uint8_t residues[6] = {0U, 0U, 0U, 0U, 0U, 0U};
    uint32_t head = 0U;
    uint32_t filled = 0U;
    uint64_t started;

    memset(result, 0, sizeof(*result));
    result->unit_id = unit_id;
    result->low = low;
    result->high = high;
    if (low >= high || high > pow10_u(MAX_TARGET_N)) {
        fprintf(stderr, "error: invalid unit bounds [%" PRIu64 ",%" PRIu64 ")\n",
                low, high);
        return -1;
    }

    errno = 0;
    if (low <= UINT64_C(11)) {
        start_prime = UINT64_C(2);
    } else {
        start_prime = primesieve_nth_prime(INT64_C(-4), low);
    }
    if (start_prime == PRIMESIEVE_ERROR || errno == EDOM) {
        fprintf(stderr, "error: predecessor lookup failed for unit %" PRIu32 "\n",
                unit_id);
        return -1;
    }

    primesieve_init(&iterator);
    primesieve_jump_to(&iterator, start_prime, high);
    started = monotonic_ns();
    for (;;) {
        const uint64_t prime = primesieve_next_prime(&iterator);
        uint32_t write_index;

        if (prime == PRIMESIEVE_ERROR || iterator.is_error != 0) {
            fprintf(stderr, "error: iterator failed for unit %" PRIu32 "\n",
                    unit_id);
            primesieve_free_iterator(&iterator);
            return -1;
        }
        if (!result->first_valid) {
            result->first_valid = true;
            result->first_prime = prime;
        }
        result->last_valid = true;
        result->last_prime = prime;
        if (!checked_add_u64(result->primes_examined, UINT64_C(1),
                             &result->primes_examined)) {
            primesieve_free_iterator(&iterator);
            return -1;
        }

        if (filled < 6U) {
            write_index = head + filled;
            if (write_index >= 6U) {
                write_index -= 6U;
            }
            primes[write_index] = prime;
            residues[write_index] = (uint8_t)(prime & UINT64_C(3));
            ++filled;
        } else {
            head = next_ring_index(head);
            write_index = head + 5U;
            if (write_index >= 6U) {
                write_index -= 6U;
            }
            primes[write_index] = prime;
            residues[write_index] = (uint8_t)(prime & UINT64_C(3));
        }

        if (filled == 6U) {
            uint32_t p4_index = head + 4U;
            if (p4_index >= 6U) {
                p4_index -= 6U;
            }
            const uint64_t anchor = primes[p4_index];
            if (anchor >= low && anchor < high) {
                if (!checked_add_u64(result->anchors_owned, UINT64_C(1),
                                     &result->anchors_owned)) {
                    primesieve_free_iterator(&iterator);
                    return -1;
                }
                if (match_645(residues, head) &&
                    !checked_add_u64(result->delta645, UINT64_C(1),
                                     &result->delta645)) {
                    primesieve_free_iterator(&iterator);
                    return -1;
                }
                if (match_646(residues, head) &&
                    !checked_add_u64(result->delta646, UINT64_C(1),
                                     &result->delta646)) {
                    primesieve_free_iterator(&iterator);
                    return -1;
                }
            }
        }

        if (progress != NULL &&
            (result->primes_examined % PROGRESS_STRIDE) == UINT64_C(0)) {
            atomic_store_explicit(&progress->primes,
                                  result->primes_examined,
                                  memory_order_relaxed);
            atomic_store_explicit(&progress->anchors,
                                  result->anchors_owned,
                                  memory_order_relaxed);
        }
        if (prime >= high) {
            break;
        }
    }
    primesieve_free_iterator(&iterator);

    if (progress != NULL) {
        atomic_store_explicit(&progress->primes, result->primes_examined,
                              memory_order_relaxed);
        atomic_store_explicit(&progress->anchors, result->anchors_owned,
                              memory_order_relaxed);
    }
    {
        const uint64_t finished = monotonic_ns();
        result->elapsed_ns =
            finished >= started ? finished - started : UINT64_C(0);
    }
    result->complete = true;
    return 0;
}

static int path_join(char output[PATH_MAX], const char *directory,
                     const char *basename)
{
    const int written = snprintf(output, PATH_MAX, "%s/%s",
                                 directory, basename);
    if (written < 0 || (size_t)written >= PATH_MAX) {
        fprintf(stderr, "error: path too long\n");
        return -1;
    }
    return 0;
}

static int group_basenames(unsigned target_n, uint32_t group_id,
                           char tsv[32], char sidecar[32])
{
    int written = snprintf(tsv, 32U, "n%u_g%02" PRIu32 ".tsv",
                           target_n, group_id);
    if (written < 0 || written > 20) {
        return -1;
    }
    written = snprintf(sidecar, 32U, "n%u_g%02" PRIu32 ".sha256",
                       target_n, group_id);
    if (written < 0 || written > 20) {
        return -1;
    }
    return 0;
}

static int aggregate_basenames(unsigned target_n,
                               char tsv[32], char sidecar[32])
{
    int written = snprintf(tsv, 32U, "n%u_all.tsv", target_n);
    if (written < 0 || written > 20) {
        return -1;
    }
    written = snprintf(sidecar, 32U, "n%u_all.sha256", target_n);
    if (written < 0 || written > 20) {
        return -1;
    }
    return 0;
}

static int fsync_retry(int fd)
{
    int status;
    do {
        status = fsync(fd);
    } while (status != 0 && errno == EINTR);
    return status;
}

static int fsync_directory(const char *directory)
{
    int fd = open(directory, O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) {
        fprintf(stderr, "error: cannot open directory %s: %s\n",
                directory, strerror(errno));
        return -1;
    }
    if (fsync_retry(fd) != 0) {
        fprintf(stderr, "error: cannot fsync directory %s: %s\n",
                directory, strerror(errno));
        (void)close(fd);
        return -1;
    }
    if (close(fd) != 0) {
        fprintf(stderr, "error: cannot close directory %s: %s\n",
                directory, strerror(errno));
        return -1;
    }
    return 0;
}

static int require_directory(const char *directory)
{
    struct stat info;
    if (stat(directory, &info) != 0) {
        fprintf(stderr, "error: output directory %s is unavailable: %s\n",
                directory, strerror(errno));
        return -1;
    }
    if (!S_ISDIR(info.st_mode)) {
        fprintf(stderr, "error: output path %s is not a directory\n",
                directory);
        return -1;
    }
    return 0;
}

static int open_atomic_temp(const char *directory, char path[PATH_MAX],
                            FILE **stream)
{
    char pattern[PATH_MAX];
    int fd;
    if (path_join(pattern, directory, ".aXXXXXX") != 0) {
        return -1;
    }
    fd = mkstemp(pattern);
    if (fd < 0) {
        fprintf(stderr, "error: mkstemp in %s failed: %s\n",
                directory, strerror(errno));
        return -1;
    }
    if (fcntl(fd, F_SETFD, FD_CLOEXEC) != 0) {
        fprintf(stderr, "error: cannot set close-on-exec: %s\n",
                strerror(errno));
        (void)close(fd);
        (void)unlink(pattern);
        return -1;
    }
    *stream = fdopen(fd, "w");
    if (*stream == NULL) {
        fprintf(stderr, "error: fdopen failed: %s\n", strerror(errno));
        (void)close(fd);
        (void)unlink(pattern);
        return -1;
    }
    (void)strncpy(path, pattern, PATH_MAX - 1U);
    path[PATH_MAX - 1U] = '\0';
    return 0;
}

static int finish_atomic_file(FILE *stream, const char *temp_path,
                              const char *final_path, const char *directory)
{
    int fd;
    if (fflush(stream) != 0) {
        fprintf(stderr, "error: fflush %s failed: %s\n",
                temp_path, strerror(errno));
        (void)fclose(stream);
        (void)unlink(temp_path);
        return -1;
    }
    fd = fileno(stream);
    if (fd < 0 || fsync_retry(fd) != 0) {
        fprintf(stderr, "error: fsync %s failed: %s\n",
                temp_path, strerror(errno));
        (void)fclose(stream);
        (void)unlink(temp_path);
        return -1;
    }
    if (fclose(stream) != 0) {
        fprintf(stderr, "error: close %s failed: %s\n",
                temp_path, strerror(errno));
        (void)unlink(temp_path);
        return -1;
    }
    if (rename(temp_path, final_path) != 0) {
        fprintf(stderr, "error: rename %s to %s failed: %s\n",
                temp_path, final_path, strerror(errno));
        (void)unlink(temp_path);
        return -1;
    }
    return fsync_directory(directory);
}

static int write_sidecar(const char *directory, const char *data_basename,
                         const char *sidecar_basename,
                         const char hash[HASH_HEX_LEN + 1U])
{
    char sidecar_path[PATH_MAX];
    char temp_path[PATH_MAX];
    FILE *stream = NULL;
    if (path_join(sidecar_path, directory, sidecar_basename) != 0 ||
        open_atomic_temp(directory, temp_path, &stream) != 0) {
        return -1;
    }
    if (fprintf(stream, "%s  %s\n", hash, data_basename) < 0) {
        fprintf(stderr, "error: cannot write checksum sidecar\n");
        (void)fclose(stream);
        (void)unlink(temp_path);
        return -1;
    }
    return finish_atomic_file(stream, temp_path, sidecar_path, directory);
}

static bool valid_hash_string(const char *text)
{
    if (strlen(text) != HASH_HEX_LEN) {
        return false;
    }
    for (size_t i = 0U; i < HASH_HEX_LEN; ++i) {
        const char c = text[i];
        if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'))) {
            return false;
        }
    }
    return true;
}

static int verify_sidecar(const char *directory, const char *data_basename,
                          const char *sidecar_basename)
{
    char data_path[PATH_MAX];
    char sidecar_path[PATH_MAX];
    char expected[HASH_HEX_LEN + 1U];
    char actual[HASH_HEX_LEN + 1U];
    char name[64];
    char line[160];
    char extra[2];
    FILE *stream;
    if (path_join(data_path, directory, data_basename) != 0 ||
        path_join(sidecar_path, directory, sidecar_basename) != 0) {
        return -1;
    }
    stream = fopen(sidecar_path, "r");
    if (stream == NULL) {
        fprintf(stderr, "error: missing sidecar %s\n", sidecar_path);
        return -1;
    }
    if (fgets(line, sizeof(line), stream) == NULL ||
        sscanf(line, "%64s  %63s%1s", expected, name, extra) != 2 ||
        !valid_hash_string(expected) ||
        strcmp(name, data_basename) != 0 ||
        fgets(extra, sizeof(extra), stream) != NULL) {
        fprintf(stderr, "error: malformed sidecar %s\n", sidecar_path);
        (void)fclose(stream);
        return -1;
    }
    if (fclose(stream) != 0 || sha256_file(data_path, actual) != 0) {
        return -1;
    }
    if (strcmp(expected, actual) != 0) {
        fprintf(stderr, "error: stale or incorrect SHA-256 for %s\n",
                data_path);
        return -1;
    }
    return 0;
}

static int current_binary_hash(char hex[HASH_HEX_LEN + 1U])
{
    return sha256_file("/proc/self/exe", hex);
}

static int parse_u64(const char *text, uint64_t maximum, uint64_t *value)
{
    uint64_t parsed = UINT64_C(0);
    if (*text == '\0') {
        return -1;
    }
    for (const unsigned char *cursor = (const unsigned char *)text;
         *cursor != '\0'; ++cursor) {
        const uint64_t digit = (uint64_t)(*cursor - (unsigned char)'0');
        if (*cursor < (unsigned char)'0' || *cursor > (unsigned char)'9' ||
            digit > maximum ||
            parsed > (maximum - digit) / UINT64_C(10)) {
            return -1;
        }
        parsed = parsed * UINT64_C(10) + digit;
    }
    *value = parsed;
    return 0;
}

static int parse_u32(const char *text, uint32_t maximum, uint32_t *value)
{
    uint64_t parsed;
    if (parse_u64(text, maximum, &parsed) != 0) {
        return -1;
    }
    *value = (uint32_t)parsed;
    return 0;
}

static size_t split_tabs(char *line, char *fields[], size_t capacity)
{
    size_t count = 0U;
    char *cursor = line;
    if (*cursor == '\0') {
        return 0U;
    }
    for (;;) {
        char *tab;
        if (count >= capacity) {
            return capacity + 1U;
        }
        fields[count++] = cursor;
        tab = strchr(cursor, '\t');
        if (tab == NULL) {
            break;
        }
        *tab = '\0';
        cursor = tab + 1;
    }
    return count;
}

static int read_line(FILE *stream, char line[LINE_CAP])
{
    size_t length;
    if (fgets(line, (int)LINE_CAP, stream) == NULL) {
        return feof(stream) != 0 ? 0 : -1;
    }
    length = strlen(line);
    if (length == 0U || line[length - 1U] != '\n') {
        return -1;
    }
    line[length - 1U] = '\0';
    if (length >= 2U && line[length - 2U] == '\r') {
        return -1;
    }
    return 1;
}

static int expect_pair(FILE *stream, const char *key, const char *value)
{
    char line[LINE_CAP];
    char expected[LINE_CAP];
    const int got = read_line(stream, line);
    const int written = snprintf(expected, sizeof(expected), "%s\t%s",
                                 key, value);
    if (written < 0 || (size_t)written >= sizeof(expected)) {
        return -1;
    }
    if (got != 1) {
        fprintf(stderr, "error: missing or malformed header key %s\n", key);
        return -1;
    }
    if (strcmp(line, expected) != 0) {
        fprintf(stderr,
                "error: manifest header mismatch for %s:"
                " expected '%s', found '%s'\n",
                key, expected, line);
        return -1;
    }
    return 0;
}

static void init_group_state(GroupState *state, unsigned target_n,
                             uint32_t group_id)
{
    uint64_t low;
    uint64_t high;
    uint32_t unit_total;
    uint32_t group_total;
    memset(state, 0, sizeof(*state));
    if (target_layout(target_n, &low, &high, &unit_total, &group_total) != 0) {
        return;
    }
    (void)low;
    (void)high;
    state->target_n = target_n;
    state->group_id = group_id;
    state->group_count = group_total;
    state->unit_total = unit_total;
    state->unit_first = group_id * GROUP_UNITS;
    state->unit_count = unit_total - state->unit_first;
    if (state->unit_count > GROUP_UNITS) {
        state->unit_count = GROUP_UNITS;
    }
}

static int validate_row(const GroupState *state, const UnitResult *row)
{
    uint64_t expected_low;
    uint64_t expected_high;
    uint64_t expected_primes;
    uint64_t pattern_total;
    const uint32_t unit_last = state->unit_first + state->unit_count;
    if (!row->complete || row->unit_id < state->unit_first ||
        row->unit_id >= unit_last ||
        unit_bounds(state->target_n, row->unit_id,
                    &expected_low, &expected_high) != 0 ||
        row->low != expected_low || row->high != expected_high ||
        !row->first_valid || !row->last_valid ||
        row->first_prime > row->last_prime ||
        row->first_prime >= row->low ||
        row->last_prime < row->high ||
        row->anchors_owned > row->primes_examined ||
        row->primes_examined > (row->high - row->low) + UINT64_C(6)) {
        return -1;
    }
    if (!checked_add_u64(row->delta645, row->delta646, &pattern_total) ||
        pattern_total > row->anchors_owned) {
        return -1;
    }
    if (row->low > UINT64_C(11) &&
        (!checked_add_u64(row->anchors_owned, UINT64_C(5),
                          &expected_primes) ||
         row->primes_examined != expected_primes)) {
        return -1;
    }
    return 0;
}

static int write_group_manifest(const char *directory,
                                const GroupState *state,
                                const char binary_hash[HASH_HEX_LEN + 1U])
{
    char data_name[32];
    char sidecar_name[32];
    char data_path[PATH_MAX];
    char temp_path[PATH_MAX];
    char hash[HASH_HEX_LEN + 1U];
    FILE *stream = NULL;

    if (group_basenames(state->target_n, state->group_id,
                        data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, data_name) != 0 ||
        open_atomic_temp(directory, temp_path, &stream) != 0) {
        return -1;
    }
#define WRITE_PAIR(KEY, FORMAT, VALUE)                                           \
    do {                                                                          \
        if (fprintf(stream, KEY "\t" FORMAT "\n", VALUE) < 0) {                  \
            goto write_failure;                                                    \
        }                                                                         \
    } while (0)
    WRITE_PAIR("schema", "%s", SCHEMA_NAME);
    WRITE_PAIR("target_n", "%u", state->target_n);
    WRITE_PAIR("group_id", "%" PRIu32, state->group_id);
    WRITE_PAIR("group_count", "%" PRIu32, state->group_count);
    WRITE_PAIR("unit_first", "%" PRIu32, state->unit_first);
    WRITE_PAIR("unit_count", "%" PRIu32, state->unit_count);
    WRITE_PAIR("unit_total", "%" PRIu32, state->unit_total);
    WRITE_PAIR("unit_width", "%" PRIu64, UNIT_WIDTH);
    WRITE_PAIR("source_sha256", "%s", SOURCE_SHA256);
    WRITE_PAIR("binary_sha256", "%s", binary_hash);
    WRITE_PAIR("backend", "%s", primesieve_version());
    WRITE_PAIR("compiler_family", "%s", COMPILER_FAMILY);
    WRITE_PAIR("compiler_version", "%s", __VERSION__);
    WRITE_PAIR("openmp", "%d", OPENMP_VALUE);
    WRITE_PAIR("columns", "%s",
               "unit_id\tlow\thigh\tstatus\tdelta645\tdelta646\t"
               "primes\tanchors\tfirst_valid\tfirst_prime\tlast_valid\t"
               "last_prime\telapsed_ns\tstop_reason");
#undef WRITE_PAIR
    for (uint32_t local = 0U; local < state->unit_count; ++local) {
        const UnitResult *row;
        if (!state->present[local]) {
            continue;
        }
        row = &state->rows[local];
        if (validate_row(state, row) != 0 ||
            fprintf(stream,
                    "%" PRIu32 "\t%" PRIu64 "\t%" PRIu64
                    "\tCOMPLETE\t%" PRIu64 "\t%" PRIu64
                    "\t%" PRIu64 "\t%" PRIu64 "\t1\t%" PRIu64
                    "\t1\t%" PRIu64 "\t%" PRIu64 "\tCOMPLETE\n",
                    row->unit_id, row->low, row->high,
                    row->delta645, row->delta646,
                    row->primes_examined, row->anchors_owned,
                    row->first_prime, row->last_prime,
                    row->elapsed_ns) < 0) {
            goto write_failure;
        }
    }
    if (finish_atomic_file(stream, temp_path, data_path, directory) != 0) {
        return -1;
    }
    stream = NULL;
    if (sha256_file(data_path, hash) != 0 ||
        write_sidecar(directory, data_name, sidecar_name, hash) != 0) {
        return -1;
    }
    return 0;

write_failure:
    fprintf(stderr, "error: cannot write group manifest\n");
    if (stream != NULL) {
        (void)fclose(stream);
    }
    (void)unlink(temp_path);
    return -1;
}

static int parse_row(char *line, const GroupState *state, UnitResult *row)
{
    char *fields[14];
    uint32_t unit_id;
    uint32_t first_valid;
    uint32_t last_valid;
    uint64_t values[9];
    const size_t count = split_tabs(line, fields, 14U);
    if (count != 14U ||
        parse_u32(fields[0], UINT32_MAX, &unit_id) != 0 ||
        parse_u64(fields[1], pow10_u(MAX_TARGET_N), &values[0]) != 0 ||
        parse_u64(fields[2], pow10_u(MAX_TARGET_N), &values[1]) != 0 ||
        strcmp(fields[3], "COMPLETE") != 0 ||
        parse_u64(fields[4], UINT64_MAX, &values[2]) != 0 ||
        parse_u64(fields[5], UINT64_MAX, &values[3]) != 0 ||
        parse_u64(fields[6], UINT64_MAX, &values[4]) != 0 ||
        parse_u64(fields[7], UINT64_MAX, &values[5]) != 0 ||
        parse_u32(fields[8], 1U, &first_valid) != 0 ||
        parse_u64(fields[9], UINT64_MAX, &values[6]) != 0 ||
        parse_u32(fields[10], 1U, &last_valid) != 0 ||
        parse_u64(fields[11], UINT64_MAX, &values[7]) != 0 ||
        parse_u64(fields[12], UINT64_MAX, &values[8]) != 0 ||
        strcmp(fields[13], "COMPLETE") != 0) {
        return -1;
    }
    memset(row, 0, sizeof(*row));
    row->complete = true;
    row->unit_id = unit_id;
    row->low = values[0];
    row->high = values[1];
    row->delta645 = values[2];
    row->delta646 = values[3];
    row->primes_examined = values[4];
    row->anchors_owned = values[5];
    row->first_valid = first_valid == 1U;
    row->first_prime = values[6];
    row->last_valid = last_valid == 1U;
    row->last_prime = values[7];
    row->elapsed_ns = values[8];
    return validate_row(state, row);
}

static int load_group_manifest(const char *directory, unsigned target_n,
                               uint32_t group_id,
                               const char binary_hash[HASH_HEX_LEN + 1U],
                               GroupState *state)
{
    char data_name[32];
    char sidecar_name[32];
    char data_path[PATH_MAX];
    char sidecar_path[PATH_MAX];
    char line[LINE_CAP];
    char number[64];
    FILE *stream;
    struct stat data_info;
    struct stat sidecar_info;
    int data_exists;
    int sidecar_exists;

    init_group_state(state, target_n, group_id);
    if (state->unit_count == 0U ||
        group_basenames(target_n, group_id, data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, data_name) != 0 ||
        path_join(sidecar_path, directory, sidecar_name) != 0) {
        return -1;
    }
    errno = 0;
    data_exists = stat(data_path, &data_info) == 0;
    if (!data_exists && errno != ENOENT) {
        fprintf(stderr, "error: cannot stat %s: %s\n",
                data_path, strerror(errno));
        return -1;
    }
    errno = 0;
    sidecar_exists = stat(sidecar_path, &sidecar_info) == 0;
    if (!sidecar_exists && errno != ENOENT) {
        fprintf(stderr, "error: cannot stat %s: %s\n",
                sidecar_path, strerror(errno));
        return -1;
    }
    if (!data_exists && !sidecar_exists) {
        return 0;
    }
    if (!data_exists || !sidecar_exists ||
        !S_ISREG(data_info.st_mode) || !S_ISREG(sidecar_info.st_mode) ||
        verify_sidecar(directory, data_name, sidecar_name) != 0) {
        fprintf(stderr, "error: incomplete or invalid manifest pair for %s\n",
                data_name);
        return -1;
    }
    stream = fopen(data_path, "r");
    if (stream == NULL) {
        return -1;
    }
#define EXPECT_NUMBER(KEY, FORMAT, VALUE)                                        \
    do {                                                                          \
        const int n_ = snprintf(number, sizeof(number), FORMAT, VALUE);            \
        if (n_ < 0 || (size_t)n_ >= sizeof(number) ||                              \
            expect_pair(stream, KEY, number) != 0) {                               \
            goto parse_failure;                                                    \
        }                                                                         \
    } while (0)
    if (expect_pair(stream, "schema", SCHEMA_NAME) != 0) {
        goto parse_failure;
    }
    EXPECT_NUMBER("target_n", "%u", state->target_n);
    EXPECT_NUMBER("group_id", "%" PRIu32, state->group_id);
    EXPECT_NUMBER("group_count", "%" PRIu32, state->group_count);
    EXPECT_NUMBER("unit_first", "%" PRIu32, state->unit_first);
    EXPECT_NUMBER("unit_count", "%" PRIu32, state->unit_count);
    EXPECT_NUMBER("unit_total", "%" PRIu32, state->unit_total);
    EXPECT_NUMBER("unit_width", "%" PRIu64, UNIT_WIDTH);
    if (expect_pair(stream, "source_sha256", SOURCE_SHA256) != 0 ||
        expect_pair(stream, "binary_sha256", binary_hash) != 0 ||
        expect_pair(stream, "backend", primesieve_version()) != 0 ||
        expect_pair(stream, "compiler_family", COMPILER_FAMILY) != 0 ||
        expect_pair(stream, "compiler_version", __VERSION__) != 0) {
        goto parse_failure;
    }
    EXPECT_NUMBER("openmp", "%d", OPENMP_VALUE);
    if (expect_pair(stream, "columns",
                    "unit_id\tlow\thigh\tstatus\tdelta645\tdelta646\t"
                    "primes\tanchors\tfirst_valid\tfirst_prime\tlast_valid\t"
                    "last_prime\telapsed_ns\tstop_reason") != 0) {
        goto parse_failure;
    }
#undef EXPECT_NUMBER
    for (;;) {
        UnitResult row;
        const int got = read_line(stream, line);
        uint32_t local;
        if (got == 0) {
            break;
        }
        if (got < 0 || parse_row(line, state, &row) != 0) {
            goto parse_failure;
        }
        local = row.unit_id - state->unit_first;
        if (local >= state->unit_count || state->present[local]) {
            goto parse_failure;
        }
        state->rows[local] = row;
        state->present[local] = true;
    }
    if (fclose(stream) != 0) {
        return -1;
    }
    return 0;

parse_failure:
    fprintf(stderr, "error: invalid manifest content or identity %s\n",
            data_path);
    (void)fclose(stream);
    return -1;
}

static uint32_t group_completed(const GroupState *state)
{
    uint32_t completed = 0U;
    for (uint32_t i = 0U; i < state->unit_count; ++i) {
        if (state->present[i]) {
            ++completed;
        }
    }
    return completed;
}

static uint64_t group_frontier(const GroupState *state)
{
    uint64_t low;
    uint64_t high;
    if (unit_bounds(state->target_n, state->unit_first, &low, &high) != 0) {
        return UINT64_C(0);
    }
    for (uint32_t i = 0U; i < state->unit_count; ++i) {
        if (!state->present[i]) {
            return low;
        }
        low = state->rows[i].high;
    }
    return low;
}

static int group_totals(const GroupState *state, bool require_complete,
                        CountTotals *totals)
{
    memset(totals, 0, sizeof(*totals));
    for (uint32_t i = 0U; i < state->unit_count; ++i) {
        const UnitResult *row;
        if (!state->present[i]) {
            if (require_complete) {
                return -1;
            }
            continue;
        }
        row = &state->rows[i];
        if (!checked_add_u64(totals->delta645, row->delta645,
                             &totals->delta645) ||
            !checked_add_u64(totals->delta646, row->delta646,
                             &totals->delta646) ||
            !checked_add_u64(totals->primes, row->primes_examined,
                             &totals->primes) ||
            !checked_add_u64(totals->anchors, row->anchors_owned,
                             &totals->anchors)) {
            return -1;
        }
    }
    return 0;
}

static void *heartbeat_main(void *argument)
{
    Heartbeat *heartbeat = (Heartbeat *)argument;
    unsigned waited = 0U;
    while (!atomic_load_explicit(&heartbeat->stop, memory_order_relaxed)) {
        struct timespec pause_time = {.tv_sec = 1, .tv_nsec = 0};
        while (nanosleep(&pause_time, &pause_time) != 0 && errno == EINTR) {
        }
        ++waited;
        if (waited < HEARTBEAT_SECONDS) {
            continue;
        }
        waited = 0U;
        {
            uint64_t in_flight_primes = UINT64_C(0);
            uint64_t in_flight_anchors = UINT64_C(0);
            const uint64_t now = monotonic_ns();
            for (int i = 0; i < heartbeat->slot_count; ++i) {
                uint64_t value =
                    atomic_load_explicit(&heartbeat->slots[i].primes,
                                         memory_order_relaxed);
                if (!checked_add_u64(in_flight_primes, value,
                                     &in_flight_primes)) {
                    in_flight_primes = UINT64_MAX;
                }
                value = atomic_load_explicit(&heartbeat->slots[i].anchors,
                                             memory_order_relaxed);
                if (!checked_add_u64(in_flight_anchors, value,
                                     &in_flight_anchors)) {
                    in_flight_anchors = UINT64_MAX;
                }
            }
            fprintf(stderr,
                    "heartbeat: n=%u group=%" PRIu32 " complete=%" PRIu32
                    "/%" PRIu32 " frontier=%" PRIu64
                    " delta=(%" PRIu64 ",%" PRIu64 ")"
                    " durable_primes=%" PRIu64
                    " in_flight_primes=%" PRIu64
                    " in_flight_anchors=%" PRIu64 " elapsed=%.1fs\n",
                    heartbeat->target_n, heartbeat->group_id,
                    atomic_load_explicit(&heartbeat->completed,
                                         memory_order_relaxed),
                    heartbeat->group_total,
                    atomic_load_explicit(&heartbeat->frontier,
                                         memory_order_relaxed),
                    atomic_load_explicit(&heartbeat->durable645,
                                         memory_order_relaxed),
                    atomic_load_explicit(&heartbeat->durable646,
                                         memory_order_relaxed),
                    atomic_load_explicit(&heartbeat->durable_primes,
                                         memory_order_relaxed),
                    in_flight_primes, in_flight_anchors,
                    now >= heartbeat->started_ns
                        ? (double)(now - heartbeat->started_ns) / 1.0e9
                        : 0.0);
        }
    }
    return NULL;
}

static void report_unit_commit(unsigned target_n, uint32_t group_id,
                               uint32_t unit_id, const UnitResult *result)
{
    fprintf(stderr,
            "commit: n=%u group=%" PRIu32
            " unit=%" PRIu32 " delta=(%" PRIu64
            ",%" PRIu64 ") elapsed=%.3fs\n",
            target_n, group_id, unit_id,
            result->delta645, result->delta646,
            (double)result->elapsed_ns / 1.0e9);
}

static int run_group(const char *directory, GroupState *state,
                     const char binary_hash[HASH_HEX_LEN + 1U])
{
    uint32_t pending[GROUP_UNITS];
    uint32_t pending_count = 0U;
    int thread_count = omp_get_max_threads();
    ProgressSlot slots[MAX_THREADS];
    Heartbeat heartbeat;
    pthread_t heartbeat_thread;
    bool heartbeat_started = false;
    int worker_failure = 0;
    int commit_failure = 0;
    CountTotals initial_totals;

    if (thread_count < 1 || thread_count > MAX_THREADS) {
        fprintf(stderr, "error: thread count must be in [1,%d]\n",
                MAX_THREADS);
        return -1;
    }
    if (group_totals(state, false, &initial_totals) != 0) {
        fprintf(stderr, "error: existing group totals overflow\n");
        return -1;
    }
    for (uint32_t i = 0U; i < state->unit_count; ++i) {
        if (!state->present[i]) {
            pending[pending_count++] = i;
        }
    }
    if (pending_count == 0U) {
        return 0;
    }

    memset(&heartbeat, 0, sizeof(heartbeat));
    for (int i = 0; i < thread_count; ++i) {
        atomic_init(&slots[i].primes, UINT64_C(0));
        atomic_init(&slots[i].anchors, UINT64_C(0));
        atomic_init(&slots[i].unit_id, UINT64_C(0));
    }
    atomic_init(&heartbeat.stop, false);
    atomic_init(&heartbeat.completed, group_completed(state));
    atomic_init(&heartbeat.durable645, initial_totals.delta645);
    atomic_init(&heartbeat.durable646, initial_totals.delta646);
    atomic_init(&heartbeat.durable_primes, initial_totals.primes);
    atomic_init(&heartbeat.frontier, group_frontier(state));
    heartbeat.slots = slots;
    heartbeat.slot_count = thread_count;
    heartbeat.target_n = state->target_n;
    heartbeat.group_id = state->group_id;
    heartbeat.group_total = state->unit_count;
    heartbeat.started_ns = monotonic_ns();

    fprintf(stderr,
            "start: n=%u group=%" PRIu32 "/%" PRIu32
            " pending=%" PRIu32 " threads=%d source=%s binary=%s\n",
            state->target_n, state->group_id, state->group_count,
            pending_count, thread_count, SOURCE_SHA256, binary_hash);
    if (pthread_create(&heartbeat_thread, NULL,
                       heartbeat_main, &heartbeat) != 0) {
        fprintf(stderr, "error: cannot start heartbeat thread\n");
        return -1;
    }
    heartbeat_started = true;

#pragma omp parallel for schedule(dynamic, 1) default(none) \
    shared(pending, pending_count, state, directory, binary_hash, slots, \
           heartbeat, worker_failure, commit_failure)
    for (int task = 0; task < (int)pending_count; ++task) {
        const uint32_t local = pending[(uint32_t)task];
        const uint32_t unit_id = state->unit_first + local;
        const int thread_id = omp_get_thread_num();
        UnitResult result;
        uint64_t low;
        uint64_t high;
        int status;

        atomic_store_explicit(&slots[thread_id].unit_id, unit_id,
                              memory_order_relaxed);
        atomic_store_explicit(&slots[thread_id].primes, UINT64_C(0),
                              memory_order_relaxed);
        atomic_store_explicit(&slots[thread_id].anchors, UINT64_C(0),
                              memory_order_relaxed);
        status = unit_bounds(state->target_n, unit_id, &low, &high);
        if (status == 0) {
            status = count_unit(unit_id, low, high,
                                &slots[thread_id], &result);
        }
        if (status != 0) {
#pragma omp atomic write
            worker_failure = 1;
        } else {
#pragma omp critical(manifest_commit)
            {
                if (commit_failure == 0) {
                    CountTotals totals;
                    state->rows[local] = result;
                    state->present[local] = true;
                    if (write_group_manifest(directory, state,
                                             binary_hash) != 0 ||
                        group_totals(state, false, &totals) != 0) {
                        state->present[local] = false;
                        memset(&state->rows[local], 0,
                               sizeof(state->rows[local]));
                        commit_failure = 1;
                    } else {
                        atomic_store_explicit(&heartbeat.completed,
                                              group_completed(state),
                                              memory_order_relaxed);
                        atomic_store_explicit(&heartbeat.durable645,
                                              totals.delta645,
                                              memory_order_relaxed);
                        atomic_store_explicit(&heartbeat.durable646,
                                              totals.delta646,
                                              memory_order_relaxed);
                        atomic_store_explicit(&heartbeat.durable_primes,
                                              totals.primes,
                                              memory_order_relaxed);
                        atomic_store_explicit(&heartbeat.frontier,
                                              group_frontier(state),
                                              memory_order_relaxed);
                        atomic_store_explicit(&slots[thread_id].primes,
                                              UINT64_C(0),
                                              memory_order_relaxed);
                        atomic_store_explicit(&slots[thread_id].anchors,
                                              UINT64_C(0),
                                              memory_order_relaxed);
                        report_unit_commit(state->target_n, state->group_id,
                                           unit_id, &result);
                    }
                }
            }
        }
        atomic_store_explicit(&slots[thread_id].primes, UINT64_C(0),
                              memory_order_relaxed);
        atomic_store_explicit(&slots[thread_id].anchors, UINT64_C(0),
                              memory_order_relaxed);
    }

    if (heartbeat_started) {
        atomic_store_explicit(&heartbeat.stop, true, memory_order_relaxed);
        if (pthread_join(heartbeat_thread, NULL) != 0) {
            fprintf(stderr, "error: cannot join heartbeat thread\n");
            return -1;
        }
    }
    if (worker_failure != 0 || commit_failure != 0 ||
        group_completed(state) != state->unit_count) {
        fprintf(stderr, "error: group %" PRIu32 " remains incomplete\n",
                state->group_id);
        return -1;
    }
    fprintf(stderr,
            "closure: n=%u group=%" PRIu32 " status=COMPLETE"
            " elapsed=%.3fs frontier=%" PRIu64 "\n",
            state->target_n, state->group_id,
            (double)(monotonic_ns() - heartbeat.started_ns) / 1.0e9,
            group_frontier(state));
    return 0;
}

static int write_aggregate(const char *directory, const Aggregate *aggregate,
                           const char binary_hash[HASH_HEX_LEN + 1U])
{
    char data_name[32];
    char sidecar_name[32];
    char data_path[PATH_MAX];
    char temp_path[PATH_MAX];
    char hash[HASH_HEX_LEN + 1U];
    FILE *stream = NULL;
    if (aggregate_basenames(aggregate->target_n,
                            data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, data_name) != 0 ||
        open_atomic_temp(directory, temp_path, &stream) != 0) {
        return -1;
    }
    if (fprintf(stream,
                "schema\t%s\n"
                "target_n\t%u\n"
                "low\t%" PRIu64 "\n"
                "high\t%" PRIu64 "\n"
                "unit_total\t%" PRIu32 "\n"
                "delta645\t%" PRIu64 "\n"
                "delta646\t%" PRIu64 "\n"
                "primes\t%" PRIu64 "\n"
                "anchors\t%" PRIu64 "\n"
                "baseline645\t%" PRIu64 "\n"
                "baseline646\t%" PRIu64 "\n"
                "total645\t%" PRIu64 "\n"
                "total646\t%" PRIu64 "\n"
                "difference\t%" PRIu64 "\n"
                "source_sha256\t%s\n"
                "binary_sha256\t%s\n"
                "backend\t%s\n"
                "complete\tYES\n",
                AGG_SCHEMA_NAME, aggregate->target_n,
                aggregate->low, aggregate->high, aggregate->unit_total,
                aggregate->delta645, aggregate->delta646,
                aggregate->primes_examined, aggregate->anchors_owned,
                aggregate->baseline645, aggregate->baseline646,
                aggregate->total645, aggregate->total646,
                aggregate->difference, SOURCE_SHA256, binary_hash,
                primesieve_version()) < 0) {
        (void)fclose(stream);
        (void)unlink(temp_path);
        return -1;
    }
    if (finish_atomic_file(stream, temp_path, data_path, directory) != 0 ||
        sha256_file(data_path, hash) != 0 ||
        write_sidecar(directory, data_name, sidecar_name, hash) != 0) {
        return -1;
    }
    return 0;
}

static int load_aggregate(const char *directory, unsigned target_n,
                          const char binary_hash[HASH_HEX_LEN + 1U],
                          Aggregate *aggregate)
{
    char data_name[32];
    char sidecar_name[32];
    char data_path[PATH_MAX];
    char line[LINE_CAP];
    char *fields[2];
    FILE *stream;
    uint64_t values[13];
    const char *keys[13] = {
        "target_n", "low", "high", "unit_total", "delta645", "delta646",
        "primes", "anchors", "baseline645", "baseline646", "total645",
        "total646", "difference"
    };
    if (aggregate_basenames(target_n, data_name, sidecar_name) != 0 ||
        verify_sidecar(directory, data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, data_name) != 0) {
        return -1;
    }
    stream = fopen(data_path, "r");
    if (stream == NULL ||
        expect_pair(stream, "schema", AGG_SCHEMA_NAME) != 0) {
        if (stream != NULL) {
            (void)fclose(stream);
        }
        return -1;
    }
    for (size_t i = 0U; i < 13U; ++i) {
        if (read_line(stream, line) != 1 ||
            split_tabs(line, fields, 2U) != 2U ||
            strcmp(fields[0], keys[i]) != 0 ||
            parse_u64(fields[1], UINT64_MAX, &values[i]) != 0) {
            (void)fclose(stream);
            return -1;
        }
    }
    if (expect_pair(stream, "source_sha256", SOURCE_SHA256) != 0 ||
        expect_pair(stream, "binary_sha256", binary_hash) != 0 ||
        expect_pair(stream, "backend", primesieve_version()) != 0 ||
        expect_pair(stream, "complete", "YES") != 0 ||
        read_line(stream, line) != 0 ||
        fclose(stream) != 0) {
        return -1;
    }
    if (values[0] != target_n || values[0] > UINT_MAX ||
        values[3] > UINT32_MAX) {
        return -1;
    }
    aggregate->target_n = (unsigned)values[0];
    aggregate->low = values[1];
    aggregate->high = values[2];
    aggregate->unit_total = (uint32_t)values[3];
    aggregate->delta645 = values[4];
    aggregate->delta646 = values[5];
    aggregate->primes_examined = values[6];
    aggregate->anchors_owned = values[7];
    aggregate->baseline645 = values[8];
    aggregate->baseline646 = values[9];
    aggregate->total645 = values[10];
    aggregate->total646 = values[11];
    aggregate->difference = values[12];
    {
        uint64_t expected_low;
        uint64_t expected_high;
        uint32_t expected_units;
        uint32_t expected_groups;
        uint64_t total645;
        uint64_t total646;
        uint64_t difference;
        uint64_t expected_primes;
        uint64_t pattern_total;
        if (target_layout(target_n, &expected_low, &expected_high,
                          &expected_units, &expected_groups) != 0 ||
            aggregate->low != expected_low ||
            aggregate->high != expected_high ||
            aggregate->unit_total != expected_units ||
            !checked_add_u64(aggregate->anchors_owned,
                             (uint64_t)aggregate->unit_total * UINT64_C(5),
                             &expected_primes) ||
            aggregate->primes_examined != expected_primes ||
            !checked_add_u64(aggregate->delta645, aggregate->delta646,
                             &pattern_total) ||
            pattern_total > aggregate->anchors_owned ||
            !checked_add_u64(aggregate->baseline645, aggregate->delta645,
                             &total645) ||
            !checked_add_u64(aggregate->baseline646, aggregate->delta646,
                             &total646) ||
            aggregate->total645 != total645 ||
            aggregate->total646 != total646) {
            return -1;
        }
        (void)expected_groups;
        difference = total645 >= total646
                         ? total645 - total646
                         : total646 - total645;
        if (aggregate->difference != difference ||
            (target_n == 12U &&
             (aggregate->baseline645 != known645[11] ||
              aggregate->baseline646 != known646[11]))) {
            return -1;
        }
    }
    return 0;
}

static int expected_baseline(const char *directory, unsigned target_n,
                             const char binary_hash[HASH_HEX_LEN + 1U],
                             uint64_t *baseline645, uint64_t *baseline646)
{
    if (target_n == 12U) {
        *baseline645 = known645[11];
        *baseline646 = known646[11];
        return 0;
    }
    if (target_n == 13U) {
        Aggregate previous;
        if (load_aggregate(directory, 12U, binary_hash, &previous) != 0) {
            fprintf(stderr,
                    "error: target 13 requires a valid n12 aggregate\n");
            return -1;
        }
        *baseline645 = previous.total645;
        *baseline646 = previous.total646;
        return 0;
    }
    return -1;
}

static int collect_campaign(const char *directory, unsigned target_n,
                            const char binary_hash[HASH_HEX_LEN + 1U],
                            bool require_complete, Aggregate *aggregate,
                            uint32_t *complete_groups)
{
    uint64_t low;
    uint64_t high;
    uint32_t unit_total;
    uint32_t group_total;
    CountTotals campaign_totals;
    *complete_groups = 0U;
    memset(&campaign_totals, 0, sizeof(campaign_totals));
    if (target_layout(target_n, &low, &high,
                      &unit_total, &group_total) != 0) {
        return -1;
    }
    for (uint32_t group = 0U; group < group_total; ++group) {
        GroupState state;
        CountTotals totals;
        if (load_group_manifest(directory, target_n, group,
                                binary_hash, &state) != 0 ||
            group_totals(&state, require_complete, &totals) != 0) {
            return -1;
        }
        if (group_completed(&state) == state.unit_count) {
            ++*complete_groups;
        } else if (require_complete) {
            return -1;
        }
        if (!checked_add_u64(campaign_totals.delta645, totals.delta645,
                             &campaign_totals.delta645) ||
            !checked_add_u64(campaign_totals.delta646, totals.delta646,
                             &campaign_totals.delta646) ||
            !checked_add_u64(campaign_totals.primes, totals.primes,
                             &campaign_totals.primes) ||
            !checked_add_u64(campaign_totals.anchors, totals.anchors,
                             &campaign_totals.anchors)) {
            return -1;
        }
    }
    memset(aggregate, 0, sizeof(*aggregate));
    aggregate->target_n = target_n;
    aggregate->low = low;
    aggregate->high = high;
    aggregate->unit_total = unit_total;
    aggregate->delta645 = campaign_totals.delta645;
    aggregate->delta646 = campaign_totals.delta646;
    aggregate->primes_examined = campaign_totals.primes;
    aggregate->anchors_owned = campaign_totals.anchors;
    return 0;
}

static int finalize_campaign(const char *directory, unsigned target_n,
                             const char binary_hash[HASH_HEX_LEN + 1U])
{
    Aggregate aggregate;
    uint32_t complete_groups;
    if (collect_campaign(directory, target_n, binary_hash, true,
                         &aggregate, &complete_groups) != 0 ||
        expected_baseline(directory, target_n, binary_hash,
                          &aggregate.baseline645,
                          &aggregate.baseline646) != 0 ||
        !checked_add_u64(aggregate.baseline645, aggregate.delta645,
                         &aggregate.total645) ||
        !checked_add_u64(aggregate.baseline646, aggregate.delta646,
                         &aggregate.total646)) {
        return -1;
    }
    aggregate.difference =
        aggregate.total645 >= aggregate.total646
            ? aggregate.total645 - aggregate.total646
            : aggregate.total646 - aggregate.total645;
    if (write_aggregate(directory, &aggregate, binary_hash) != 0) {
        return -1;
    }
    fprintf(stderr,
            "aggregate: n=%u delta=(%" PRIu64 ",%" PRIu64
            ") total=(%" PRIu64 ",%" PRIu64 ") difference=%" PRIu64 "\n",
            target_n, aggregate.delta645, aggregate.delta646,
            aggregate.total645, aggregate.total646, aggregate.difference);
    return 0;
}

static int verify_aggregate_values(const Aggregate *actual,
                                   const Aggregate *expected)
{
    return actual->target_n == expected->target_n &&
           actual->unit_total == expected->unit_total &&
           actual->low == expected->low &&
           actual->high == expected->high &&
           actual->delta645 == expected->delta645 &&
           actual->delta646 == expected->delta646 &&
           actual->primes_examined == expected->primes_examined &&
           actual->anchors_owned == expected->anchors_owned &&
           actual->baseline645 == expected->baseline645 &&
           actual->baseline646 == expected->baseline646 &&
           actual->total645 == expected->total645 &&
           actual->total646 == expected->total646 &&
           actual->difference == expected->difference
               ? 0
               : -1;
}

static int command_next(unsigned target_n, const char *directory,
                        const char binary_hash[HASH_HEX_LEN + 1U])
{
    uint64_t low;
    uint64_t high;
    uint32_t unit_total;
    uint32_t group_total;
    if (require_directory(directory) != 0 ||
        target_layout(target_n, &low, &high,
                      &unit_total, &group_total) != 0) {
        return -1;
    }
    (void)low;
    (void)high;
    (void)unit_total;
    if (target_n == 13U) {
        uint64_t baseline645;
        uint64_t baseline646;
        if (expected_baseline(directory, target_n, binary_hash,
                              &baseline645, &baseline646) != 0) {
            return -1;
        }
    }
    for (uint32_t group = 0U; group < group_total; ++group) {
        GroupState state;
        if (load_group_manifest(directory, target_n, group,
                                binary_hash, &state) != 0) {
            return -1;
        }
        if (group_completed(&state) < state.unit_count) {
            if (run_group(directory, &state, binary_hash) != 0) {
                return -1;
            }
            if (group + 1U == group_total) {
                return finalize_campaign(directory, target_n, binary_hash);
            }
            return 0;
        }
    }
    return finalize_campaign(directory, target_n, binary_hash);
}

static int command_status(unsigned target_n, const char *directory,
                          const char binary_hash[HASH_HEX_LEN + 1U])
{
    uint64_t low;
    uint64_t high;
    uint32_t unit_total;
    uint32_t group_total;
    uint32_t complete_groups = 0U;
    uint32_t complete_units = 0U;
    uint64_t delta645 = UINT64_C(0);
    uint64_t delta646 = UINT64_C(0);
    if (require_directory(directory) != 0 ||
        target_layout(target_n, &low, &high,
                      &unit_total, &group_total) != 0) {
        return -1;
    }
    for (uint32_t group = 0U; group < group_total; ++group) {
        GroupState state;
        CountTotals totals;
        if (load_group_manifest(directory, target_n, group,
                                binary_hash, &state) != 0 ||
            group_totals(&state, false, &totals) != 0 ||
            !checked_add_u64(delta645, totals.delta645, &delta645) ||
            !checked_add_u64(delta646, totals.delta646, &delta646)) {
            return -1;
        }
        complete_units += group_completed(&state);
        if (group_completed(&state) == state.unit_count) {
            ++complete_groups;
        }
    }
    printf("target_n\t%u\nrange\t%" PRIu64 "\t%" PRIu64
           "\ngroups\t%" PRIu32 "\t%" PRIu32
           "\nunits\t%" PRIu32 "\t%" PRIu32
           "\npartial_delta\t%" PRIu64 "\t%" PRIu64 "\n",
           target_n, low, high, complete_groups, group_total,
           complete_units, unit_total, delta645, delta646);
    return 0;
}

static int command_verify(unsigned target_n, const char *directory,
                          const char binary_hash[HASH_HEX_LEN + 1U])
{
    Aggregate expected;
    Aggregate actual;
    uint32_t complete_groups;
    if (require_directory(directory) != 0 ||
        collect_campaign(directory, target_n, binary_hash, true,
                         &expected, &complete_groups) != 0 ||
        expected_baseline(directory, target_n, binary_hash,
                          &expected.baseline645,
                          &expected.baseline646) != 0 ||
        !checked_add_u64(expected.baseline645, expected.delta645,
                         &expected.total645) ||
        !checked_add_u64(expected.baseline646, expected.delta646,
                         &expected.total646)) {
        fprintf(stderr, "error: campaign is incomplete\n");
        return -1;
    }
    expected.difference =
        expected.total645 >= expected.total646
            ? expected.total645 - expected.total646
            : expected.total646 - expected.total645;
    if (load_aggregate(directory, target_n, binary_hash, &actual) != 0 ||
        verify_aggregate_values(&actual, &expected) != 0) {
        fprintf(stderr, "error: aggregate is missing, stale, or inconsistent\n");
        return -1;
    }
    printf("VERIFIED\tn=%u\tdelta645=%" PRIu64
           "\tdelta646=%" PRIu64 "\ttotal645=%" PRIu64
           "\ttotal646=%" PRIu64 "\tdifference=%" PRIu64 "\n",
           target_n, actual.delta645, actual.delta646,
           actual.total645, actual.total646, actual.difference);
    return 0;
}

static int add_totals(CountTotals *target, const UnitResult *row)
{
    return checked_add_u64(target->delta645, row->delta645,
                           &target->delta645) &&
           checked_add_u64(target->delta646, row->delta646,
                           &target->delta646) &&
           checked_add_u64(target->primes, row->primes_examined,
                           &target->primes) &&
           checked_add_u64(target->anchors, row->anchors_owned,
                           &target->anchors)
               ? 0
               : -1;
}

static int count_partition(uint64_t low, uint64_t high, uint32_t units,
                           int threads, CountTotals *totals,
                           uint64_t *elapsed_ns)
{
    UnitResult *rows;
    int failure = 0;
    uint64_t width;
    uint64_t base_width;
    uint64_t remainder;
    uint64_t started;
    if (low >= high || high > pow10_u(MAX_TARGET_N) ||
        units == 0U || threads < 1 || threads > MAX_THREADS) {
        return -1;
    }
    width = high - low;
    if ((uint64_t)units > width) {
        return -1;
    }
    base_width = width / (uint64_t)units;
    remainder = width % (uint64_t)units;
    if (base_width == UINT64_C(0)) {
        return -1;
    }
    started = monotonic_ns();
    rows = calloc((size_t)units, sizeof(*rows));
    if (rows == NULL) {
        return -1;
    }
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 1) default(none) \
    shared(rows, units, low, base_width, remainder, failure)
    for (int64_t i = 0; i < (int64_t)units; ++i) {
        const uint64_t index = (uint64_t)i;
        const uint64_t extra_before =
            index < remainder ? index : remainder;
        const uint64_t unit_low =
            low + index * base_width + extra_before;
        const uint64_t unit_high =
            unit_low + base_width + (index < remainder ? UINT64_C(1)
                                                       : UINT64_C(0));
        if (unit_low >= unit_high ||
            count_unit((uint32_t)i, unit_low, unit_high, NULL,
                       &rows[(size_t)i]) != 0) {
#pragma omp atomic write
            failure = 1;
        }
    }
    memset(totals, 0, sizeof(*totals));
    if (failure == 0) {
        for (uint32_t i = 0U; i < units; ++i) {
            if (add_totals(totals, &rows[i]) != 0) {
                failure = 1;
                break;
            }
        }
    }
    free(rows);
    *elapsed_ns = monotonic_ns() - started;
    return failure == 0 ? 0 : -1;
}

static unsigned owned_match(const uint64_t primes[6],
                            const uint8_t residues[6],
                            uint64_t low, uint64_t high,
                            bool pattern645)
{
    if (!(low <= primes[4] && primes[4] < high)) {
        return 0U;
    }
    if (pattern645) {
        static const uint8_t expected[6] = {3U, 1U, 1U, 1U, 1U, 3U};
        return memcmp(residues, expected, sizeof(expected)) == 0 ? 1U : 0U;
    }
    {
        static const uint8_t expected[6] = {1U, 3U, 3U, 3U, 3U, 1U};
        return memcmp(residues, expected, sizeof(expected)) == 0 ? 1U : 0U;
    }
}

static int self_test_fixtures(void)
{
    static const uint64_t primes[6] = {
        UINT64_C(101), UINT64_C(103), UINT64_C(107),
        UINT64_C(109), UINT64_C(113), UINT64_C(127)
    };
    static const uint8_t patterns[2][6] = {
        {3U, 1U, 1U, 1U, 1U, 3U},
        {1U, 3U, 3U, 3U, 3U, 1U}
    };
    for (size_t pattern = 0U; pattern < 2U; ++pattern) {
        for (size_t position = 0U; position < 6U; ++position) {
            const unsigned expected_low = primes[position] <= primes[4] ? 1U : 0U;
            const unsigned expected_high = primes[4] < primes[position] ? 1U : 0U;
            if (owned_match(primes, patterns[pattern], primes[position],
                            UINT64_C(128), pattern == 0U) != expected_low ||
                owned_match(primes, patterns[pattern], UINT64_C(100),
                            primes[position], pattern == 0U) != expected_high) {
                fprintf(stderr,
                        "self-test: boundary fixture failed pattern=%zu pos=%zu\n",
                        pattern, position);
                return -1;
            }
        }
        {
            uint8_t nonmatch[6];
            memcpy(nonmatch, patterns[pattern], sizeof(nonmatch));
            nonmatch[3] = nonmatch[3] == 1U ? 3U : 1U;
            if (owned_match(primes, nonmatch, UINT64_C(100),
                            UINT64_C(128), pattern == 0U) != 0U) {
                fprintf(stderr,
                        "self-test: adjacent nonmatch accepted pattern=%zu\n",
                        pattern);
                return -1;
            }
        }
    }
    return 0;
}

static int self_test_known(unsigned maximum_n)
{
    for (unsigned n = 1U; n <= maximum_n; ++n) {
        UnitResult result;
        if (count_unit(0U, UINT64_C(0), pow10_u(n), NULL, &result) != 0 ||
            result.delta645 != known645[n] ||
            result.delta646 != known646[n]) {
            fprintf(stderr,
                    "self-test: known replay n=%u got=(%" PRIu64 ",%" PRIu64
                    ") expected=(%" PRIu64 ",%" PRIu64 ")\n",
                    n, result.delta645, result.delta646,
                    known645[n], known646[n]);
            return -1;
        }
    }
    return 0;
}

static int self_test_partition(void)
{
    CountTotals serial;
    CountTotals t1;
    CountTotals t2;
    CountTotals t4;
    CountTotals t8;
    CountTotals t16;
    CountTotals uneven;
    uint64_t elapsed;
    UnitResult whole;
    UnitResult uneven_whole;
    const uint64_t low = UINT64_C(1000000);
    const uint64_t high = UINT64_C(10000000);
    if (count_unit(0U, low, high, NULL, &whole) != 0 ||
        count_partition(low, high, 17U, 1, &t1, &elapsed) != 0 ||
        count_partition(low, high, 17U, 2, &t2, &elapsed) != 0 ||
        count_partition(low, high, 17U, 4, &t4, &elapsed) != 0 ||
        count_partition(low, high, 17U, 8, &t8, &elapsed) != 0 ||
        count_partition(low, high, 17U, 16, &t16, &elapsed) != 0 ||
        count_unit(0U, UINT64_C(100), UINT64_C(106), NULL,
                   &uneven_whole) != 0 ||
        count_partition(UINT64_C(100), UINT64_C(106), 4U, 4,
                        &uneven, &elapsed) != 0) {
        return -1;
    }
    memset(&serial, 0, sizeof(serial));
    serial.delta645 = whole.delta645;
    serial.delta646 = whole.delta646;
    serial.anchors = whole.anchors_owned;
    if (serial.delta645 != t1.delta645 || serial.delta646 != t1.delta646 ||
        serial.delta645 != t2.delta645 || serial.delta646 != t2.delta646 ||
        serial.delta645 != t4.delta645 || serial.delta646 != t4.delta646 ||
        serial.delta645 != t8.delta645 || serial.delta646 != t8.delta646 ||
        serial.delta645 != t16.delta645 || serial.delta646 != t16.delta646 ||
        serial.anchors != t1.anchors || serial.anchors != t2.anchors ||
        serial.anchors != t4.anchors || serial.anchors != t8.anchors ||
        serial.anchors != t16.anchors ||
        uneven_whole.delta645 != uneven.delta645 ||
        uneven_whole.delta646 != uneven.delta646 ||
        uneven_whole.anchors_owned != uneven.anchors) {
        fprintf(stderr, "self-test: serial/partition/thread mismatch\n");
        return -1;
    }
    return 0;
}

static int make_test_directory(char path[PATH_MAX])
{
    const char *base = "/tmp/a09264x.XXXXXX";
    if (strlen(base) >= PATH_MAX) {
        return -1;
    }
    (void)strcpy(path, base);
    return mkdtemp(path) != NULL ? 0 : -1;
}

static int remove_test_directory(const char *directory)
{
    DIR *stream = opendir(directory);
    const struct dirent *entry;
    if (stream == NULL) {
        return -1;
    }
    while ((entry = readdir(stream)) != NULL) {
        char path[PATH_MAX];
        if (strcmp(entry->d_name, ".") == 0 ||
            strcmp(entry->d_name, "..") == 0) {
            continue;
        }
        if (path_join(path, directory, entry->d_name) != 0 ||
            unlink(path) != 0) {
            (void)closedir(stream);
            return -1;
        }
    }
    if (closedir(stream) != 0 || rmdir(directory) != 0) {
        return -1;
    }
    return 0;
}

static void fake_complete_row(unsigned target_n, uint32_t unit_id,
                              UnitResult *row)
{
    memset(row, 0, sizeof(*row));
    row->complete = true;
    row->unit_id = unit_id;
    (void)unit_bounds(target_n, unit_id, &row->low, &row->high);
    row->primes_examined = UINT64_C(6);
    row->anchors_owned = UINT64_C(1);
    row->first_valid = true;
    row->first_prime = row->low - UINT64_C(7);
    row->last_valid = true;
    row->last_prime = row->high + UINT64_C(1);
    row->elapsed_ns = UINT64_C(1);
}

static int append_line_and_rehash(const char *directory, const char *line)
{
    char data_name[32];
    char sidecar_name[32];
    char data_path[PATH_MAX];
    char hash[HASH_HEX_LEN + 1U];
    FILE *stream;
    if (group_basenames(12U, 0U, data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, data_name) != 0) {
        return -1;
    }
    stream = fopen(data_path, "a");
    if (stream == NULL || fputs(line, stream) == EOF ||
        fflush(stream) != 0 || fsync_retry(fileno(stream)) != 0 ||
        fclose(stream) != 0 || sha256_file(data_path, hash) != 0 ||
        write_sidecar(directory, data_name, sidecar_name, hash) != 0) {
        return -1;
    }
    return 0;
}

static int expect_appended_manifest_rejected(
    const char *directory, const GroupState *valid_state,
    const char binary_hash[HASH_HEX_LEN + 1U], const char *hostile_line)
{
    GroupState loaded;
    if (write_group_manifest(directory, valid_state, binary_hash) != 0 ||
        append_line_and_rehash(directory, hostile_line) != 0 ||
        load_group_manifest(directory, 12U, 0U,
                            binary_hash, &loaded) == 0) {
        return -1;
    }
    return 0;
}

static int self_test_manifest(const char binary_hash[HASH_HEX_LEN + 1U])
{
    char directory[PATH_MAX];
    GroupState state;
    GroupState loaded;
    Aggregate aggregate;
    Aggregate aggregate_loaded;
    char data_name[32];
    char sidecar_name[32];
    char data_path[PATH_MAX];
    FILE *stream;
    int status = -1;
    if (make_test_directory(directory) != 0) {
        return -1;
    }
    init_group_state(&state, 12U, 0U);

    /* zero, one, several out of order, and all-complete state matrix */
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) != 0 ||
        group_completed(&loaded) != 0U) {
        goto cleanup;
    }
    fake_complete_row(12U, 0U, &state.rows[0]);
    state.present[0] = true;
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) != 0 ||
        group_completed(&loaded) != 1U) {
        goto cleanup;
    }
    fake_complete_row(12U, 2U, &state.rows[2]);
    state.present[2] = true;
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) != 0 ||
        group_completed(&loaded) != 2U ||
        group_totals(&loaded, true, &(CountTotals){0}) == 0) {
        goto cleanup;
    }
    for (uint32_t i = 0U; i < state.unit_count; ++i) {
        fake_complete_row(12U, i, &state.rows[i]);
        state.present[i] = true;
    }
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) != 0 ||
        group_completed(&loaded) != state.unit_count ||
        group_totals(&loaded, true, &(CountTotals){0}) != 0) {
        goto cleanup;
    }

    /* Exact binary identity remains a fail-closed trust boundary. */
    char wrong_binary_hash[HASH_HEX_LEN + 1U];
    memset(wrong_binary_hash, '0', HASH_HEX_LEN);
    wrong_binary_hash[HASH_HEX_LEN] = '\0';
    if (strcmp(wrong_binary_hash, binary_hash) == 0) {
        memset(wrong_binary_hash, '1', HASH_HEX_LEN);
    }
    if (load_group_manifest(directory, 12U, 0U,
                            wrong_binary_hash, &loaded) == 0) {
        goto cleanup;
    }

    /* Duplicate with a freshly matching hash must fail in the parser. */
    if (append_line_and_rehash(
            directory,
            "0\t100000000000\t110000000000\tCOMPLETE\t0\t0\t6\t1\t"
            "1\t99999999993\t1\t110000000001\t1\tCOMPLETE\n") != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) == 0) {
        goto cleanup;
    }

    /* A malformed row with a freshly matching hash must fail in the parser. */
    if (expect_appended_manifest_rejected(
            directory, &state, binary_hash, "malformed\trow\n") != 0 ||
        expect_appended_manifest_rejected(
            directory, &state, binary_hash, "malformed\trow\r\n") != 0 ||
        expect_appended_manifest_rejected(
            directory, &state, binary_hash, "truncated\trow") != 0 ||
        expect_appended_manifest_rejected(
            directory, &state, binary_hash,
            "1\t110000000001\t120000000000\tCOMPLETE\t0\t0\t6\t1\t"
            "1\t109999999993\t1\t120000000001\t1\tCOMPLETE\n") != 0 ||
        expect_appended_manifest_rejected(
            directory, &state, binary_hash,
            " 1\t110000000000\t120000000000\tCOMPLETE-like\t0\t0\t6\t1\t"
            "1\t109999999993\t1\t120000000001\t1\tCOMPLETE\n") != 0) {
        goto cleanup;
    }

    /* A stale sidecar must fail before parsing. */
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        group_basenames(12U, 0U, data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, data_name) != 0) {
        goto cleanup;
    }
    stream = fopen(data_path, "a");
    if (stream == NULL || fputs("torn", stream) == EOF ||
        fclose(stream) != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) == 0) {
        goto cleanup;
    }

    /* A missing member of the durable pair must fail closed. */
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        group_basenames(12U, 0U, data_name, sidecar_name) != 0 ||
        path_join(data_path, directory, sidecar_name) != 0 ||
        unlink(data_path) != 0 ||
        load_group_manifest(directory, 12U, 0U, binary_hash, &loaded) == 0) {
        goto cleanup;
    }

    /* Wrong range with a current sidecar must fail closed. */
    fake_complete_row(12U, 0U, &state.rows[0]);
    state.rows[0].low += UINT64_C(1);
    if (write_group_manifest(directory, &state, binary_hash) == 0) {
        goto cleanup;
    }
    fake_complete_row(12U, 0U, &state.rows[0]);

    /* Exact halo and mutually exclusive pattern invariants must fail closed. */
    state.rows[0].primes_examined += UINT64_C(1);
    if (write_group_manifest(directory, &state, binary_hash) == 0) {
        goto cleanup;
    }
    fake_complete_row(12U, 0U, &state.rows[0]);
    state.rows[0].delta645 = UINT64_C(1);
    state.rows[0].delta646 = UINT64_C(1);
    if (write_group_manifest(directory, &state, binary_hash) == 0) {
        goto cleanup;
    }
    fake_complete_row(12U, 0U, &state.rows[0]);

    /* Exercise large positive aggregate formatting and checksum round-trip. */
    memset(&aggregate, 0, sizeof(aggregate));
    aggregate.target_n = 12U;
    aggregate.low = UINT64_C(100000000000);
    aggregate.high = UINT64_C(1000000000000);
    aggregate.unit_total = 90U;
    aggregate.delta645 = UINT64_C(600000000);
    aggregate.delta646 = UINT64_C(599000000);
    aggregate.primes_examined = UINT64_C(1200000450);
    aggregate.anchors_owned = UINT64_C(1200000000);
    aggregate.baseline645 = known645[11];
    aggregate.baseline646 = known646[11];
    aggregate.total645 = UINT64_C(658448789);
    aggregate.total646 = UINT64_C(657446494);
    aggregate.difference = UINT64_C(1002295);
    if (write_aggregate(directory, &aggregate, binary_hash) != 0 ||
        load_aggregate(directory, 12U, binary_hash, &aggregate_loaded) != 0 ||
        verify_aggregate_values(&aggregate_loaded, &aggregate) != 0) {
        goto cleanup;
    }
    status = 0;

cleanup:
    if (remove_test_directory(directory) != 0) {
        status = -1;
    }
    return status;
}

static int self_test_production_smoke(
    const char binary_hash[HASH_HEX_LEN + 1U])
{
    char directory[PATH_MAX];
    GroupState state;
    GroupState loaded;
    CountTotals totals;
    int status = -1;

    if (make_test_directory(directory) != 0) {
        return -1;
    }
    init_group_state(&state, 12U, 0U);
    for (uint32_t i = 1U; i < state.unit_count; ++i) {
        fake_complete_row(12U, i, &state.rows[i]);
        state.present[i] = true;
    }
    if (write_group_manifest(directory, &state, binary_hash) != 0 ||
        load_group_manifest(directory, 12U, 0U,
                            binary_hash, &loaded) != 0 ||
        group_completed(&loaded) + 1U != loaded.unit_count ||
        run_group(directory, &loaded, binary_hash) != 0 ||
        load_group_manifest(directory, 12U, 0U,
                            binary_hash, &state) != 0 ||
        group_completed(&state) != state.unit_count ||
        validate_row(&state, &state.rows[0]) != 0 ||
        group_totals(&state, true, &totals) != 0 ||
        totals.primes != totals.anchors +
                             (uint64_t)state.unit_count * UINT64_C(5)) {
        goto cleanup;
    }
    status = 0;

cleanup:
    if (remove_test_directory(directory) != 0) {
        status = -1;
    }
    if (status == 0) {
        fprintf(stderr, "SELF-TEST PRODUCTION-SMOKE: PASS\n");
    } else {
        fprintf(stderr, "SELF-TEST PRODUCTION-SMOKE: FAIL\n");
    }
    return status;
}

static int parse_target(const char *text, unsigned *target_n);

static int self_test_numeric(void)
{
    uint64_t low;
    uint64_t high;
    uint32_t units;
    uint32_t groups;
    uint64_t last_low;
    uint64_t last_high;
    char name[32];
    char sidecar[32];
    unsigned parsed_target;
    if (target_layout(13U, &low, &high, &units, &groups) != 0 ||
        low != UINT64_C(1000000000000) ||
        high != UINT64_C(10000000000000) ||
        units != 900U || groups != 10U ||
        unit_bounds(13U, 899U, &last_low, &last_high) != 0 ||
        last_low != UINT64_C(9990000000000) ||
        last_high != UINT64_C(10000000000000) ||
        target_layout(14U, &low, &high, &units, &groups) == 0 ||
        unit_bounds(13U, 900U, &last_low, &last_high) == 0 ||
        group_basenames(13U, 9U, name, sidecar) != 0 ||
        strlen(sidecar) > 20U ||
        parse_target("12", &parsed_target) != 0 ||
        parsed_target != 12U ||
        parse_target("13", &parsed_target) != 0 ||
        parsed_target != 13U ||
        parse_target("012", &parsed_target) == 0 ||
        parse_target("0013", &parsed_target) == 0 ||
        parse_target("+12", &parsed_target) == 0 ||
        parse_target(" 12", &parsed_target) == 0) {
        return -1;
    }
    return 0;
}

static int self_test_quick(const char binary_hash[HASH_HEX_LEN + 1U])
{
    char hash[HASH_HEX_LEN + 1U];
    static const char expected[] =
        "ba7816bf8f01cfea414140de5dae2223"
        "b00361a396177a9cb410ff61f20015ad";
    if (sha256_bytes("abc", 3U, hash) != 0 ||
        strcmp(hash, expected) != 0 ||
        self_test_numeric() != 0 ||
        self_test_fixtures() != 0 ||
        self_test_known(8U) != 0 ||
        self_test_partition() != 0 ||
        self_test_manifest(binary_hash) != 0) {
        fprintf(stderr, "SELF-TEST QUICK: FAIL\n");
        return -1;
    }
    fprintf(stderr, "SELF-TEST QUICK: PASS\n");
    return 0;
}

static int self_test_full(const char binary_hash[HASH_HEX_LEN + 1U])
{
    uint64_t cumulative645 = known645[8];
    uint64_t cumulative646 = known646[8];
    if (self_test_quick(binary_hash) != 0) {
        return -1;
    }
    for (unsigned n = 9U; n <= 11U; ++n) {
        CountTotals delta;
        uint64_t elapsed;
        const uint64_t low = pow10_u(n - 1U);
        const uint64_t high = pow10_u(n);
        uint32_t units =
            (uint32_t)((high - low + UNIT_WIDTH - UINT64_C(1)) / UNIT_WIDTH);
        if (units == 0U) {
            units = 1U;
        }
        if (count_partition(low, high, units, 8, &delta, &elapsed) != 0 ||
            !checked_add_u64(cumulative645, delta.delta645, &cumulative645) ||
            !checked_add_u64(cumulative646, delta.delta646, &cumulative646) ||
            cumulative645 != known645[n] ||
            cumulative646 != known646[n]) {
            fprintf(stderr, "SELF-TEST FULL: replay failed at n=%u\n", n);
            return -1;
        }
        fprintf(stderr,
                "replay: n=%u delta=(%" PRIu64 ",%" PRIu64
                ") total=(%" PRIu64 ",%" PRIu64 ") elapsed=%.3fs\n",
                n, delta.delta645, delta.delta646,
                cumulative645, cumulative646,
                (double)elapsed / 1.0e9);
    }
    fprintf(stderr, "SELF-TEST FULL: PASS\n");
    return 0;
}

static int self_test_benchmark(void)
{
    static const int threads[3] = {1, 8, 16};
    CountTotals reference;
    bool have_reference = false;
    const uint64_t low = UINT64_C(100000000000);
    const uint64_t high = UINT64_C(260000000000);
    for (size_t i = 0U; i < 3U; ++i) {
        CountTotals totals;
        uint64_t elapsed;
        double seconds;
        double numeric_rate;
        double prime_rate;
        if (count_partition(low, high, 16U, threads[i],
                            &totals, &elapsed) != 0 ||
            elapsed == UINT64_C(0)) {
            return -1;
        }
        if (!have_reference) {
            reference = totals;
            have_reference = true;
        } else if (totals.delta645 != reference.delta645 ||
                   totals.delta646 != reference.delta646 ||
                   totals.anchors != reference.anchors) {
            fprintf(stderr, "benchmark: thread determinism failed\n");
            return -1;
        }
        seconds = (double)elapsed / 1.0e9;
        numeric_rate = (double)(high - low) / seconds;
        prime_rate = (double)totals.anchors / seconds;
        printf("BENCH\tT=%d\tlow=%" PRIu64 "\thigh=%" PRIu64
               "\tseconds=%.6f\tnumeric_per_s=%.3f\tanchors_per_s=%.3f"
               "\tdelta645=%" PRIu64 "\tdelta646=%" PRIu64 "\n",
               threads[i], low, high, seconds, numeric_rate, prime_rate,
               totals.delta645, totals.delta646);
    }
    fprintf(stderr, "SELF-TEST BENCHMARK: PASS\n");
    return 0;
}

static void usage(FILE *stream)
{
    fprintf(stream,
            "Usage:\n"
            "  %s next TARGET_N DIRECTORY\n"
            "  %s status TARGET_N DIRECTORY\n"
            "  %s verify TARGET_N DIRECTORY\n"
            "  %s self-test [quick|full|benchmark|production-smoke]\n"
            "\n"
            "TARGET_N is exactly 12 or 13. Target 13 is technical headroom,\n"
            "not an authorization; it also requires a valid n12 aggregate.\n"
            "DIRECTORY must already exist. OMP_NUM_THREADS is an exact decimal\n"
            "integer in 1..16, without a sign, whitespace, or leading zero;\n"
            "the default is 16. No arbitrary bounds or scientific parameters\n"
            "are accepted.\n",
            PROGRAM_NAME, PROGRAM_NAME, PROGRAM_NAME, PROGRAM_NAME);
}

static int parse_target(const char *text, unsigned *target_n)
{
    uint32_t value;
    if ((strcmp(text, "12") != 0 && strcmp(text, "13") != 0) ||
        parse_u32(text, MAX_TARGET_N, &value) != 0 ||
        value < MIN_TARGET_N) {
        return -1;
    }
    *target_n = value;
    return 0;
}

int main(int argc, char *argv[])
{
    char binary_hash[HASH_HEX_LEN + 1U];
    const char *thread_environment;
    primesieve_set_num_threads(1);
    if (strncmp(primesieve_version(), "12.", 3U) != 0) {
        fprintf(stderr, "error: libprimesieve 12.x is required, found %s\n",
                primesieve_version());
        return EXIT_FAILURE;
    }
    thread_environment = getenv("OMP_NUM_THREADS");
    omp_set_dynamic(0);
    if (thread_environment == NULL) {
        omp_set_num_threads(16);
    } else {
        uint32_t requested_threads;
        if (thread_environment[0] == '\0' ||
            (thread_environment[0] == '0' &&
             thread_environment[1] != '\0') ||
            parse_u32(thread_environment, MAX_THREADS,
                      &requested_threads) != 0 ||
            requested_threads == 0U) {
            fprintf(stderr, "error: OMP_NUM_THREADS must be in [1,%d]\n",
                    MAX_THREADS);
            return EXIT_FAILURE;
        }
        omp_set_num_threads((int)requested_threads);
    }
    if (!valid_hash_string(SOURCE_SHA256)) {
        fprintf(stderr, "error: invalid embedded source SHA-256\n");
        return EXIT_FAILURE;
    }
    if (current_binary_hash(binary_hash) != 0 ||
        !valid_hash_string(binary_hash)) {
        return EXIT_FAILURE;
    }
    if (argc >= 2 && strcmp(argv[1], "self-test") == 0) {
        const char *mode;
        if (argc > 3) {
            usage(stderr);
            return EXIT_FAILURE;
        }
        mode = argc == 3 ? argv[2] : "quick";
        if (strcmp(mode, "quick") == 0) {
            return self_test_quick(binary_hash) == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
        if (strcmp(mode, "full") == 0) {
            return self_test_full(binary_hash) == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
        if (strcmp(mode, "benchmark") == 0) {
            return self_test_benchmark() == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
        if (strcmp(mode, "production-smoke") == 0) {
            return self_test_production_smoke(binary_hash) == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
        usage(stderr);
        return EXIT_FAILURE;
    }
    if (argc == 4) {
        unsigned target_n;
        if (parse_target(argv[2], &target_n) != 0) {
            fprintf(stderr, "error: TARGET_N must be 12 or 13\n");
            return EXIT_FAILURE;
        }
        if (strcmp(argv[1], "next") == 0) {
            return command_next(target_n, argv[3], binary_hash) == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
        if (strcmp(argv[1], "status") == 0) {
            return command_status(target_n, argv[3], binary_hash) == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
        if (strcmp(argv[1], "verify") == 0) {
            return command_verify(target_n, argv[3], binary_hash) == 0
                       ? EXIT_SUCCESS
                       : EXIT_FAILURE;
        }
    }
    usage(stderr);
    return EXIT_FAILURE;
}
