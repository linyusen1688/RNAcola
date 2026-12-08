/*
 * clscore.c —— 空间转录组基因共定位分析（C 版本）
 *
 * 与 cal_clscore.py 逻辑等价：
 *   * 线程并行（代替 Python 的多进程 + SharedMemory）
 *   * 均匀网格做邻域查询（代替 cKDTree）
 *   * 断点续算：每完成一个 permutation 原子写入 checkpoint，重跑自动续写
 *   * 随机数逐位复刻 numpy（SeedSequence + PCG64 + Generator.shuffle）
 *   * 输出按 (observe_gene, reference_gene) 排序，结果可复现
 *
 * 编译（注意不要开 -ffast-math，否则浮点结果会与 Python 版有细微差异）：
 *   Linux : gcc -O3 -std=c11 -ffp-contract=off -pthread clscore.c -o clscore -lm
 *   MinGW : gcc -O3 -std=c11 -ffp-contract=off clscore.c -o clscore.exe
 *   MSVC  : cl /O2 /std:c11 clscore.c /Fe:clscore.exe
 */

#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <signal.h>
#include <errno.h>
#include <time.h>

#ifdef _WIN32
#  define WIN32_LEAN_AND_MEAN
#  include <windows.h>
#  include <direct.h>
#  include <io.h>
#else
#  include <pthread.h>
#  include <unistd.h>
#  include <sys/stat.h>
#  include <sys/types.h>
#endif

/* ---- 前向声明（定义在第 1 节「基础工具」） ---- */
static void die(const char *msg);
static void *xmalloc(size_t n);
static void *xcalloc(size_t n, size_t sz);
static void *xrealloc(void *p, size_t n);
static char *xstrdup(const char *s);

/* ---- 前向声明（定义在第 5 节「CSV 读取」） ---- */
static int read_line(FILE *f, char **buf, size_t *cap);
static int split_csv(char *line, char **fields, int max_fields);

/* ============================================================
 * 0. 平台抽象层
 * ============================================================ */

typedef void (*thread_fn)(void *);

typedef struct { thread_fn fn; void *arg; } ThreadArg;

#ifdef _WIN32

typedef HANDLE thread_t;
typedef CRITICAL_SECTION mutex_t;

static void mutex_init(mutex_t *m) { InitializeCriticalSection(m); }
static void mutex_lock(mutex_t *m) { EnterCriticalSection(m); }
static void mutex_unlock(mutex_t *m) { LeaveCriticalSection(m); }
static void mutex_destroy(mutex_t *m) { DeleteCriticalSection(m); }

static DWORD WINAPI thread_trampoline(LPVOID p)
{
    ThreadArg *ta = (ThreadArg *)p;
    ta->fn(ta->arg);
    free(ta);
    return 0;
}

static void thread_start(thread_t *t, thread_fn fn, void *arg)
{
    ThreadArg *ta = (ThreadArg *)xmalloc(sizeof(ThreadArg));
    ta->fn = fn; ta->arg = arg;
    *t = CreateThread(NULL, 0, thread_trampoline, ta, 0, NULL);
}

static void thread_join(thread_t t) { WaitForSingleObject(t, INFINITE); CloseHandle(t); }
static int make_dir(const char *path) { return _mkdir(path); }
static int sync_file(FILE *f) { return _commit(_fileno(f)); }
static int replace_file(const char *from, const char *to)
{
    return MoveFileExA(from, to, MOVEFILE_REPLACE_EXISTING) ? 0 : -1;
}

#else /* POSIX */

typedef pthread_t thread_t;
typedef pthread_mutex_t mutex_t;

static void mutex_init(mutex_t *m) { pthread_mutex_init(m, NULL); }
static void mutex_lock(mutex_t *m) { pthread_mutex_lock(m); }
static void mutex_unlock(mutex_t *m) { pthread_mutex_unlock(m); }
static void mutex_destroy(mutex_t *m) { pthread_mutex_destroy(m); }

static void *thread_trampoline(void *p)
{
    ThreadArg *ta = (ThreadArg *)p;
    ta->fn(ta->arg);
    free(ta);
    return NULL;
}

static void thread_start(thread_t *t, thread_fn fn, void *arg)
{
    ThreadArg *ta = (ThreadArg *)xmalloc(sizeof(ThreadArg));
    ta->fn = fn; ta->arg = arg;
    pthread_create(t, NULL, thread_trampoline, ta);
}

static void thread_join(thread_t t) { pthread_join(t, NULL); }
static int make_dir(const char *path) { return mkdir(path, 0777); }
static int sync_file(FILE *f) { return fsync(fileno(f)); }
static int replace_file(const char *from, const char *to) { return rename(from, to); }

#endif

/* ============================================================
 * 1. 基础工具
 * ============================================================ */

static void die(const char *msg)
{
    fprintf(stderr, "ERROR: %s\n", msg);
    exit(1);
}

static void *xmalloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory");
    return p;
}

static void *xcalloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz ? sz : 1);
    if (!p) die("out of memory");
    return p;
}

static void *xrealloc(void *p, size_t n)
{
    void *q = realloc(p, n ? n : 1);
    if (!q) die("out of memory");
    return q;
}

static char *xstrdup(const char *s)
{
    size_t n = strlen(s) + 1;
    char *p = (char *)xmalloc(n);
    memcpy(p, s, n);
    return p;
}

static double now_seconds(void)
{
#ifdef _WIN32
    LARGE_INTEGER freq, cnt;
    QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&cnt);
    return (double)cnt.QuadPart / (double)freq.QuadPart;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#endif
}

static void mkdir_p(const char *path)
{
    char *tmp = xstrdup(path);
    size_t len = strlen(tmp);
    for (size_t i = 1; i < len; i++) {
        char c = tmp[i];
        if (c == '/' || c == '\\') {
            tmp[i] = '\0';
            make_dir(tmp);
            tmp[i] = c;
        }
    }
    make_dir(tmp);
    free(tmp);
}

static void mkdir_parent(const char *filepath)
{
    const char *slash = strrchr(filepath, '/');
    const char *bslash = strrchr(filepath, '\\');
    const char *p = slash;
    if (bslash && (!p || bslash > p)) p = bslash;
    if (!p || p == filepath) return;
    char *dir = (char *)xmalloc((size_t)(p - filepath) + 1);
    memcpy(dir, filepath, (size_t)(p - filepath));
    dir[p - filepath] = '\0';
    mkdir_p(dir);
    free(dir);
}

static uint64_t mix64(uint64_t z)
{
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* ============================================================
 * 2. numpy 兼容随机数：SeedSequence + PCG64 + Generator.shuffle
 * ============================================================ */

#define INIT_A 0x43B0D7E5u
#define MULT_A 0x931E8875u
#define INIT_B 0x8B51F9DDu
#define MULT_B 0x58F38DEDu
#define MIX_MULT_L 0xCA01F9DDu
#define MIX_MULT_R 0x4973F715u
#define XSHIFT 16
#define POOL_SIZE 4

typedef struct { uint64_t hi, lo; } u128;

static void mul64(uint64_t a, uint64_t b, uint64_t *hi, uint64_t *lo)
{
    uint64_t a0 = a & 0xFFFFFFFFULL, a1 = a >> 32;
    uint64_t b0 = b & 0xFFFFFFFFULL, b1 = b >> 32;
    uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFULL) + (p10 & 0xFFFFFFFFULL);
    *lo = (p00 & 0xFFFFFFFFULL) | (mid << 32);
    *hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

static u128 mul128(u128 a, u128 b)   /* mod 2^128 */
{
    uint64_t h1, l1, h2, l2, h3, l3;
    mul64(a.lo, b.lo, &h1, &l1);
    mul64(a.lo, b.hi, &h2, &l2);
    mul64(a.hi, b.lo, &h3, &l3);
    u128 r;
    r.lo = l1;
    r.hi = h1 + l2 + l3;
    return r;
}

static u128 add128(u128 a, u128 b)
{
    u128 r;
    r.lo = a.lo + b.lo;
    r.hi = a.hi + b.hi + (r.lo < a.lo ? 1ULL : 0ULL);
    return r;
}

static const u128 PCG_MULT = { 2549297995355413924ULL, 4865540595714422341ULL };

typedef struct {
    u128 state;
    u128 inc;
    int has_uint32;
    uint32_t uinteger;
} pcg64_t;

static void pcg_step(pcg64_t *r) { r->state = add128(mul128(r->state, PCG_MULT), r->inc); }

static uint64_t pcg_next64(pcg64_t *r)
{
    pcg_step(r);
    uint64_t x = r->state.hi ^ r->state.lo;
    unsigned rot = (unsigned)(r->state.hi >> 58);   /* state >> 122 */
    return (x >> rot) | (x << ((64u - rot) & 63u));
}

/* numpy 的 next_uint32：先返回低 32 位，高 32 位缓存到下一次 */
static uint32_t pcg_next32(pcg64_t *r)
{
    if (r->has_uint32) { r->has_uint32 = 0; return r->uinteger; }
    uint64_t v = pcg_next64(r);
    r->has_uint32 = 1;
    r->uinteger = (uint32_t)(v >> 32);
    return (uint32_t)(v & 0xFFFFFFFFULL);
}

static uint32_t hashmix32(uint32_t value, uint32_t *hash_const)
{
    value ^= *hash_const;
    *hash_const = (*hash_const) * MULT_A;
    value *= *hash_const;
    value ^= value >> XSHIFT;
    return value;
}

static uint32_t mix32(uint32_t x, uint32_t y)
{
    uint32_t result = MIX_MULT_L * x - MIX_MULT_R * y;
    result ^= result >> XSHIFT;
    return result;
}

static void pcg64_init(pcg64_t *r, uint64_t seed)
{
    uint32_t entropy[POOL_SIZE];
    int n_ent = 0;
    memset(entropy, 0, sizeof(entropy));
    if (seed == 0) {
        entropy[n_ent++] = 0;
    } else {
        uint64_t v = seed;
        while (v > 0 && n_ent < POOL_SIZE) {
            entropy[n_ent++] = (uint32_t)(v & 0xFFFFFFFFULL);
            v >>= 32;
        }
    }

    uint32_t pool[POOL_SIZE];
    uint32_t hash_const = INIT_A;
    for (int i = 0; i < POOL_SIZE; i++)
        pool[i] = hashmix32(i < n_ent ? entropy[i] : 0u, &hash_const);

    for (int i_src = 0; i_src < POOL_SIZE; i_src++)
        for (int i_dst = 0; i_dst < POOL_SIZE; i_dst++) {
            if (i_src == i_dst) continue;
            pool[i_dst] = mix32(pool[i_dst], hashmix32(pool[i_src], &hash_const));
        }

    uint64_t words[4];
    uint32_t hash_const_b = INIT_B;
    for (int i = 0; i < 8; i++) {
        uint32_t dv = pool[i % POOL_SIZE];
        dv ^= hash_const_b;
        hash_const_b = hash_const_b * MULT_B;
        dv *= hash_const_b;
        dv ^= dv >> XSHIFT;
        words[i / 2] = (i % 2 == 0) ? (uint64_t)dv : (words[i / 2] | ((uint64_t)dv << 32));
    }

    u128 initstate, initseq;
    initstate.hi = words[0]; initstate.lo = words[1];
    initseq.hi = words[2];   initseq.lo = words[3];

    r->state.hi = 0; r->state.lo = 0;
    r->inc.hi = (initseq.hi << 1) | (initseq.lo >> 63);
    r->inc.lo = (initseq.lo << 1) | 1ULL;
    pcg_step(r);
    r->state = add128(r->state, initstate);
    pcg_step(r);
    r->has_uint32 = 0;
    r->uinteger = 0;
}

static uint64_t random_interval(pcg64_t *r, uint64_t max)
{
    if (max == 0) return 0;
    uint64_t mask = max;
    mask |= mask >> 1; mask |= mask >> 2; mask |= mask >> 4;
    mask |= mask >> 8; mask |= mask >> 16; mask |= mask >> 32;
    if (max <= 0xFFFFFFFFULL) {
        uint64_t v;
        do { v = (uint64_t)pcg_next32(r) & mask; } while (v > max);
        return v;
    }
    uint64_t v;
    do { v = pcg_next64(r) & mask; } while (v > max);
    return v;
}

static void shuffle_int32(int32_t *a, size_t n, pcg64_t *r)
{
    for (size_t i = n; i > 1; i--) {
        size_t j = (size_t)random_interval(r, (uint64_t)(i - 1));
        if (j != i - 1) { int32_t t = a[i - 1]; a[i - 1] = a[j]; a[j] = t; }
    }
}

/* ============================================================
 * 3. 字符串 -> id 映射
 * ============================================================ */

typedef struct {
    char **names;
    size_t n, cap;
    size_t *slot;
    size_t slot_cap;
} StrMap;

static uint64_t hash_str(const char *s)
{
    uint64_t h = 1469598103934665603ULL;
    while (*s) { h ^= (unsigned char)(*s++); h *= 1099511628211ULL; }
    return h;
}

static void strmap_init(StrMap *m)
{
    m->names = NULL; m->n = 0; m->cap = 0;
    m->slot_cap = 1024;
    m->slot = (size_t *)xcalloc(m->slot_cap, sizeof(size_t));
}

static void strmap_rehash(StrMap *m, size_t new_cap)
{
    size_t *old = m->slot;
    size_t old_cap = m->slot_cap;
    m->slot = (size_t *)xcalloc(new_cap, sizeof(size_t));
    m->slot_cap = new_cap;
    for (size_t i = 0; i < old_cap; i++) {
        if (old[i] == 0) continue;
        size_t idx = old[i] - 1;
        size_t pos = (size_t)(hash_str(m->names[idx]) & (new_cap - 1));
        while (m->slot[pos] != 0) pos = (pos + 1) & (new_cap - 1);
        m->slot[pos] = idx + 1;
    }
    free(old);
}

static size_t strmap_get_or_add(StrMap *m, const char *name)
{
    if ((m->n + 1) * 2 > m->slot_cap) strmap_rehash(m, m->slot_cap * 2);
    size_t pos = (size_t)(hash_str(name) & (m->slot_cap - 1));
    while (m->slot[pos] != 0) {
        size_t idx = m->slot[pos] - 1;
        if (strcmp(m->names[idx], name) == 0) return idx;
        pos = (pos + 1) & (m->slot_cap - 1);
    }
    if (m->n == m->cap) {
        m->cap = m->cap ? m->cap * 2 : 256;
        m->names = (char **)xrealloc(m->names, m->cap * sizeof(char *));
    }
    m->names[m->n] = xstrdup(name);
    m->slot[pos] = m->n + 1;
    return m->n++;
}

/* 只查不加；找不到返回 (size_t)-1 */
static size_t strmap_find(const StrMap *m, const char *name)
{
    if (m->slot_cap == 0) return (size_t)-1;
    size_t pos = (size_t)(hash_str(name) & (m->slot_cap - 1));
    while (m->slot[pos] != 0) {
        size_t idx = m->slot[pos] - 1;
        if (strcmp(m->names[idx], name) == 0) return idx;
        pos = (pos + 1) & (m->slot_cap - 1);
    }
    return (size_t)-1;
}

/* ============================================================
 * 3b. 目标基因对集合（pair_id = obs * n_genes + ref）
 * ============================================================ */

typedef struct {
    uint64_t *ids;      /* 已排序的 pair_id */
    size_t n;
    size_t cap;
    size_t *slot;       /* 开放寻址索引，0 表示空 */
    size_t slot_cap;
} PairSet;

static void pairset_init(PairSet *s)
{
    s->ids = NULL; s->n = 0; s->cap = 0;
    s->slot_cap = 1024;
    s->slot = (size_t *)xcalloc(s->slot_cap, sizeof(size_t));
}

static void pairset_free(PairSet *s) { free(s->ids); free(s->slot); }

static void pairset_add(PairSet *s, uint64_t id)
{
    /* 先查重 */
    size_t pos = (size_t)(mix64(id) & (s->slot_cap - 1));
    while (s->slot[pos] != 0) {
        if (s->ids[s->slot[pos] - 1] == id) return;
        pos = (pos + 1) & (s->slot_cap - 1);
    }
    if (s->n == s->cap) {
        s->cap = s->cap ? s->cap * 2 : 256;
        s->ids = (uint64_t *)xrealloc(s->ids, s->cap * sizeof(uint64_t));
    }
    s->ids[s->n] = id;
    s->slot[pos] = s->n + 1;
    s->n++;

    if ((s->n + 1) * 2 > s->slot_cap) {
        size_t new_cap = s->slot_cap * 2;
        free(s->slot);
        s->slot = (size_t *)xcalloc(new_cap, sizeof(size_t));
        s->slot_cap = new_cap;
        for (size_t i = 0; i < s->n; i++) {
            size_t p2 = (size_t)(mix64(s->ids[i]) & (new_cap - 1));
            while (s->slot[p2] != 0) p2 = (p2 + 1) & (new_cap - 1);
            s->slot[p2] = i + 1;
        }
    }
}

static int pairset_has(const PairSet *s, uint64_t id)
{
    if (s->n == 0) return 0;
    size_t pos = (size_t)(mix64(id) & (s->slot_cap - 1));
    while (s->slot[pos] != 0) {
        if (s->ids[s->slot[pos] - 1] == id) return 1;
        pos = (pos + 1) & (s->slot_cap - 1);
    }
    return 0;
}

/* ============================================================
 * 3c. 读取基因对文件（两列 CSV）
 * ============================================================ */

typedef struct {
    char **a;
    char **b;
    size_t n, cap;
} PairNames;

static void pairnames_push(PairNames *pn, const char *a, const char *b)
{
    if (pn->n == pn->cap) {
        pn->cap = pn->cap ? pn->cap * 2 : 128;
        pn->a = (char **)xrealloc(pn->a, pn->cap * sizeof(char *));
        pn->b = (char **)xrealloc(pn->b, pn->cap * sizeof(char *));
    }
    pn->a[pn->n] = xstrdup(a);
    pn->b[pn->n] = xstrdup(b);
    pn->n++;
}

static void trim_inplace(char *s)
{
    size_t len = strlen(s);
    size_t b = 0;
    while (b < len && (s[b] == ' ' || s[b] == '\t' || s[b] == '\r' || s[b] == '\n')) b++;
    size_t e = len;
    while (e > b && (s[e - 1] == ' ' || s[e - 1] == '\t' || s[e - 1] == '\r' || s[e - 1] == '\n')) e--;
    if (e > b) memmove(s, s + b, e - b);
    s[e - b] = '\0';
}

/* 与 Python 版 _PAIR_HEADER_NAMES 保持一致 */
static int is_pair_header(const char *a, const char *b)
{
    static const char *names[] = {
        "observe_gene", "reference_gene", "gene", "gene_a", "gene_b",
        "gene1", "gene2", "obs", "ref", "a", "b", "observe", "reference",
        "gene_name_1", "gene_name_2", "gene_name", "target_a", "target_b", NULL
    };
    int ha = 0, hb = 0;
    for (int i = 0; names[i]; i++) {
        if (strcmp(a, names[i]) == 0) ha = 1;
        if (strcmp(b, names[i]) == 0) hb = 1;
    }
    return ha && hb;
}

static void load_pair_file(const char *path, PairNames *out)
{
    FILE *f = fopen(path, "rb");
    if (!f) die("cannot open pair file");

    char *line = NULL;
    size_t cap = 0;
    char *fields[8];
    int line_no = 0;

    while (read_line(f, &line, &cap)) {
        line_no++;
        if (line_no == 1 && (unsigned char)line[0] == 0xEF && (unsigned char)line[1] == 0xBB &&
            (unsigned char)line[2] == 0xBF)
            memmove(line, line + 3, strlen(line) - 2);

        int nf = split_csv(line, fields, 8);
        if (nf < 2) continue;

        trim_inplace(fields[0]);
        trim_inplace(fields[1]);
        if (fields[0][0] == '\0' || fields[1][0] == '\0') continue;

        if (line_no == 1 && is_pair_header(fields[0], fields[1])) continue;

        pairnames_push(out, fields[0], fields[1]);
    }

    free(line);
    fclose(f);

    if (out->n == 0) die("基因对文件为空或没有有效行");
}

typedef struct { const char *name; size_t idx; } NameIdx;

static int cmp_nameidx(const void *a, const void *b)
{
    const NameIdx *x = (const NameIdx *)a;
    const NameIdx *y = (const NameIdx *)b;
    int c = strcmp(x->name, y->name);
    if (c != 0) return c;
    return (x->idx < y->idx) ? -1 : (x->idx > y->idx ? 1 : 0);
}

/* 按名字排序，返回 old_id -> new_id 与 new_id -> old_id */
static void sorted_order(const StrMap *m, size_t **old_to_new, size_t **new_to_old)
{
    NameIdx *arr = (NameIdx *)xmalloc(m->n * sizeof(NameIdx));
    for (size_t i = 0; i < m->n; i++) { arr[i].name = m->names[i]; arr[i].idx = i; }
    qsort(arr, m->n, sizeof(NameIdx), cmp_nameidx);
    size_t *o2n = (size_t *)xmalloc((m->n ? m->n : 1) * sizeof(size_t));
    size_t *n2o = (size_t *)xmalloc((m->n ? m->n : 1) * sizeof(size_t));
    for (size_t i = 0; i < m->n; i++) { o2n[arr[i].idx] = i; n2o[i] = arr[i].idx; }
    free(arr);
    *old_to_new = o2n;
    *new_to_old = n2o;
}

/* ============================================================
 * 4. 配置
 * ============================================================ */

#define MODE_GLOBAL 0
#define MODE_CELL_TYPE 1

typedef struct {
    const char *input_file;
    const char *output_file;
    const char *pair_file;
    const char *checkpoint_dir;
    int tile_size;
    double max_radius;
    double radius_step;
    int n_permutations;
    int permutation_mode;
    int n_workers;
    int min_observe_count;
    double eps;
    uint64_t random_seed;
    char **select_cell;
    int n_select_cell;
    int no_reverse;
    int checkpoint_every;
    int resume;
    int clear_checkpoint;
} Options;

static void usage(const char *prog)
{
    fprintf(stderr,
        "Usage: %s -i INPUT.csv -o OUTPUT.tsv [options]\n"
        "  --pair-file FILE           CSV with 2 columns (observe_gene, reference_gene);\n"
        "                             only these pairs are computed, reverse pair added\n"
        "                             automatically. Omit to compute all pairs.\n"
        "  --no-reverse               with --pair-file: do NOT add the reverse pair,\n"
        "                             compute only the direction written in the file.\n"
        "  --checkpoint-dir DIR       checkpoint dir (default: directory of --output)\n"
        "  --checkpoint-every N       write checkpoint every N permutations (default 1)\n"
        "  --no-resume                ignore existing checkpoint\n"
        "  --clear-checkpoint         delete checkpoint after success\n"
        "  --tile-size N              tile size (default 100)\n"
        "  --max-radius R             max radius (default 2.0)\n"
        "  --radius-step S            radius step (default 0.2)\n"
        "  --n-permutations N         number of permutations (default 100)\n"
        "  --permutation-mode M       global | cell_type (default cell_type)\n"
        "  --n-workers N              threads (default 5)\n"
        "  --min-observe-count N      min gene count (default 5)\n"
        "  --eps E                    numerical epsilon (default 1e-12)\n"
        "  --random-seed S            random seed (default 42)\n"
        "  --select-cell A B C ...    keep only these cell types\n",
        prog);
}

static Options parse_args(int argc, char **argv)
{
    Options o;
    memset(&o, 0, sizeof(o));
    o.tile_size = 100;
    o.max_radius = 2.0;
    o.radius_step = 0.2;
    o.n_permutations = 100;
    o.permutation_mode = MODE_CELL_TYPE;
    o.n_workers = 5;
    o.min_observe_count = 5;
    o.eps = 1e-12;
    o.random_seed = 42;
    o.checkpoint_every = 1;
    o.resume = 1;
    o.select_cell = (char **)xcalloc((size_t)argc + 1, sizeof(char *));

    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
#define NEED(n) do { if (i + (n) >= argc) { usage(argv[0]); die("missing value"); } } while (0)
        if (!strcmp(a, "-i") || !strcmp(a, "--input")) { NEED(1); o.input_file = argv[++i]; }
        else if (!strcmp(a, "-o") || !strcmp(a, "--output")) { NEED(1); o.output_file = argv[++i]; }
        else if (!strcmp(a, "--pair-file")) { NEED(1); o.pair_file = argv[++i]; }
        else if (!strcmp(a, "--no-reverse")) { o.no_reverse = 1; }
        else if (!strcmp(a, "--checkpoint-dir")) { NEED(1); o.checkpoint_dir = argv[++i]; }
        else if (!strcmp(a, "--checkpoint-every")) { NEED(1); o.checkpoint_every = atoi(argv[++i]); }
        else if (!strcmp(a, "--no-resume")) { o.resume = 0; }
        else if (!strcmp(a, "--clear-checkpoint")) { o.clear_checkpoint = 1; }
        else if (!strcmp(a, "--tile-size")) { NEED(1); o.tile_size = atoi(argv[++i]); }
        else if (!strcmp(a, "--max-radius")) { NEED(1); o.max_radius = atof(argv[++i]); }
        else if (!strcmp(a, "--radius-step")) { NEED(1); o.radius_step = atof(argv[++i]); }
        else if (!strcmp(a, "--n-permutations")) { NEED(1); o.n_permutations = atoi(argv[++i]); }
        else if (!strcmp(a, "--permutation-mode")) {
            NEED(1);
            const char *m = argv[++i];
            if (!strcmp(m, "global")) o.permutation_mode = MODE_GLOBAL;
            else if (!strcmp(m, "cell_type")) o.permutation_mode = MODE_CELL_TYPE;
            else die("unknown permutation mode");
        }
        else if (!strcmp(a, "--n-workers")) { NEED(1); o.n_workers = atoi(argv[++i]); }
        else if (!strcmp(a, "--min-observe-count")) { NEED(1); o.min_observe_count = atoi(argv[++i]); }
        else if (!strcmp(a, "--eps")) { NEED(1); o.eps = atof(argv[++i]); }
        else if (!strcmp(a, "--random-seed")) { NEED(1); o.random_seed = strtoull(argv[++i], NULL, 10); }
        else if (!strcmp(a, "--select-cell")) {
            while (i + 1 < argc && argv[i + 1][0] != '-')
                o.select_cell[o.n_select_cell++] = argv[++i];
        }
        else if (!strcmp(a, "-h") || !strcmp(a, "--help")) { usage(argv[0]); exit(0); }
        else { fprintf(stderr, "unknown option: %s\n", a); usage(argv[0]); exit(1); }
#undef NEED
    }

    if (!o.input_file || !o.output_file) { usage(argv[0]); die("-i and -o are required"); }
    if (o.n_permutations < 0) die("--n-permutations must be >= 0");
    if (o.tile_size <= 0) die("--tile-size must be > 0");
    if (o.radius_step <= 0) die("--radius-step must be > 0");
    if (o.checkpoint_every < 1) o.checkpoint_every = 1;
    if (o.n_workers < 1) o.n_workers = 1;
    return o;
}

/* ============================================================
 * 5. CSV 读取
 * ============================================================ */

static int read_line(FILE *f, char **buf, size_t *cap)
{
    if (*buf == NULL) { *cap = 1 << 16; *buf = (char *)xmalloc(*cap); }
    size_t len = 0;
    int c;
    while ((c = fgetc(f)) != EOF) {
        if (len + 2 > *cap) { *cap *= 2; *buf = (char *)xrealloc(*buf, *cap); }
        if (c == '\n') break;
        (*buf)[len++] = (char)c;
    }
    if (c == EOF && len == 0) return 0;
    (*buf)[len] = '\0';
    if (len > 0 && (*buf)[len - 1] == '\r') (*buf)[--len] = '\0';
    return 1;
}

static int split_csv(char *line, char **fields, int max_fields)
{
    int n = 0;
    char *p = line;
    while (n < max_fields) {
        char *start;
        if (*p == '"') {
            p++;
            start = p;
            char *w = p;
            while (*p) {
                if (*p == '"') {
                    if (*(p + 1) == '"') { *w++ = '"'; p += 2; }
                    else { p++; break; }
                } else {
                    *w++ = *p++;
                }
            }
            *w = '\0';
            fields[n++] = start;
            if (*p == ',') { p++; continue; }
            break;
        }
        start = p;
        while (*p && *p != ',') p++;
        if (*p == ',') { *p = '\0'; p++; fields[n++] = start; continue; }
        fields[n++] = start;
        break;
    }
    return n;
}

typedef struct {
    float *x, *y;
    int32_t *gene_raw;
    int32_t *cell_raw;
    size_t n, cap;
} Points;

static void points_push(Points *P, float x, float y, int32_t g, int32_t c)
{
    if (P->n == P->cap) {
        P->cap = P->cap ? P->cap * 2 : (size_t)1 << 16;
        P->x = (float *)xrealloc(P->x, P->cap * sizeof(float));
        P->y = (float *)xrealloc(P->y, P->cap * sizeof(float));
        P->gene_raw = (int32_t *)xrealloc(P->gene_raw, P->cap * sizeof(int32_t));
        P->cell_raw = (int32_t *)xrealloc(P->cell_raw, P->cap * sizeof(int32_t));
    }
    P->x[P->n] = x; P->y[P->n] = y;
    P->gene_raw[P->n] = g; P->cell_raw[P->n] = c;
    P->n++;
}

static void load_transcripts(const Options *opt, Points *P, StrMap *genes, StrMap *cells)
{
    FILE *f = fopen(opt->input_file, "rb");
    if (!f) die("cannot open input file");

    char *line = NULL;
    size_t cap = 0;
    char *fields[16];
    int first = 1;

    while (read_line(f, &line, &cap)) {
        if (first) {
            first = 0;
            if ((unsigned char)line[0] == 0xEF && (unsigned char)line[1] == 0xBB &&
                (unsigned char)line[2] == 0xBF)
                memmove(line, line + 3, strlen(line) - 2);
            continue;
        }
        int nf = split_csv(line, fields, 16);
        if (nf < 6) continue;

        char *endx = NULL, *endy = NULL;
        double xv = strtod(fields[1], &endx);
        double yv = strtod(fields[2], &endy);
        if (endx == fields[1] || endy == fields[2]) continue;
        if (!isfinite(xv) || !isfinite(yv)) continue;

        if (opt->n_select_cell > 0) {
            int keep = 0;
            for (int k = 0; k < opt->n_select_cell; k++)
                if (!strcmp(opt->select_cell[k], fields[5])) { keep = 1; break; }
            if (!keep) continue;
        }

        size_t gi = strmap_get_or_add(genes, fields[0]);
        size_t ci = strmap_get_or_add(cells, fields[5]);
        points_push(P, (float)xv, (float)yv, (int32_t)gi, (int32_t)ci);
    }

    free(line);
    fclose(f);
}

/* ============================================================
 * 6. Tile
 * ============================================================ */

typedef struct {
    int64_t tx, ty;
    size_t start, end;
} Tile;

typedef struct {
    Tile *tiles;
    size_t n;
    uint32_t *order;
    size_t *slot;
    size_t slot_cap;
} TileSet;

static size_t tile_lookup(const TileSet *ts, int64_t tx, int64_t ty)
{
    uint64_t h = mix64((uint64_t)tx * 0x9E3779B97F4A7C15ULL ^ (uint64_t)ty);
    size_t pos = (size_t)(h & (ts->slot_cap - 1));
    while (ts->slot[pos] != 0) {
        const Tile *t = &ts->tiles[ts->slot[pos] - 1];
        if (t->tx == tx && t->ty == ty) return ts->slot[pos] - 1;
        pos = (pos + 1) & (ts->slot_cap - 1);
    }
    return (size_t)-1;
}

static const uint64_t *g_tkey = NULL;

static int cmp_order_by_key(const void *a, const void *b)
{
    uint32_t ia = *(const uint32_t *)a, ib = *(const uint32_t *)b;
    uint64_t ka = g_tkey[ia], kb = g_tkey[ib];
    if (ka != kb) return (ka < kb) ? -1 : 1;
    return (ia < ib) ? -1 : (ia > ib ? 1 : 0);
}

static void build_tiles(TileSet *ts, const float *x, const float *y, size_t n, int tile_size)
{
    ts->n = 0;
    ts->order = NULL;
    ts->slot = NULL;
    ts->slot_cap = 0;
    ts->tiles = NULL;
    if (n == 0) return;

    /* 每个点的 tile 坐标 */
    int64_t min_tx = 0, min_ty = 0;
    uint64_t *tkey = (uint64_t *)xmalloc(n * sizeof(uint64_t));
    for (size_t i = 0; i < n; i++) {
        int64_t tx = (int64_t)floor((double)x[i] / (double)tile_size);
        int64_t ty = (int64_t)floor((double)y[i] / (double)tile_size);
        if (i == 0) { min_tx = tx; min_ty = ty; }
        else {
            if (tx < min_tx) min_tx = tx;
            if (ty < min_ty) min_ty = ty;
        }
        tkey[i] = ((uint64_t)(ty - min_ty) << 32) | (uint64_t)(tx - min_tx);
    }
    /* min 可能被更新过，重算一次 key 保证偏移一致 */
    for (size_t i = 0; i < n; i++) {
        int64_t tx = (int64_t)floor((double)x[i] / (double)tile_size);
        int64_t ty = (int64_t)floor((double)y[i] / (double)tile_size);
        tkey[i] = ((uint64_t)(ty - min_ty) << 32) | (uint64_t)(tx - min_tx);
    }

    uint32_t *order = (uint32_t *)xmalloc(n * sizeof(uint32_t));
    for (size_t i = 0; i < n; i++) order[i] = (uint32_t)i;
    g_tkey = tkey;
    qsort(order, n, sizeof(uint32_t), cmp_order_by_key);
    g_tkey = NULL;

    size_t cap = 1024;
    ts->tiles = (Tile *)xmalloc(cap * sizeof(Tile));
    size_t i = 0;
    while (i < n) {
        uint64_t k = tkey[order[i]];
        size_t j = i + 1;
        while (j < n && tkey[order[j]] == k) j++;
        if (ts->n == cap) { cap *= 2; ts->tiles = (Tile *)xrealloc(ts->tiles, cap * sizeof(Tile)); }
        ts->tiles[ts->n].ty = (int64_t)(k >> 32) + min_ty;
        ts->tiles[ts->n].tx = (int64_t)(k & 0xFFFFFFFFULL) + min_tx;
        ts->tiles[ts->n].start = i;
        ts->tiles[ts->n].end = j;
        ts->n++;
        i = j;
    }
    free(tkey);
    ts->order = order;

    ts->slot_cap = 1024;
    while (ts->slot_cap < ts->n * 2) ts->slot_cap *= 2;
    ts->slot = (size_t *)xcalloc(ts->slot_cap, sizeof(size_t));
    for (size_t k = 0; k < ts->n; k++) {
        uint64_t h = mix64((uint64_t)ts->tiles[k].tx * 0x9E3779B97F4A7C15ULL ^
                           (uint64_t)ts->tiles[k].ty);
        size_t pos = (size_t)(h & (ts->slot_cap - 1));
        while (ts->slot[pos] != 0) pos = (pos + 1) & (ts->slot_cap - 1);
        ts->slot[pos] = k + 1;
    }
}

/* ============================================================
 * 7. 全局统计状态
 * ============================================================ */

#define NSHARD 64
#define FLUSH_ROWS 100000

typedef struct {
    size_t n_radii;
    double *radii;

    uint64_t *keys;
    int64_t *slot;
    size_t slot_cap;
    size_t n_pairs, pairs_cap;

    int64_t *real_counts;
    double *null_sum;
    double *null_sumsq;
    int32_t *extreme;

    /* 当前 permutation 的临时累计矩阵（置换结束后统一结算并清零） */
    int64_t *perm_counts;

    mutex_t shards[NSHARD];
} GlobalState;

static uint32_t shard_of(int32_t obs, int32_t ref)
{
    uint64_t key = ((uint64_t)(uint32_t)obs << 32) | (uint32_t)ref;
    return (uint32_t)(mix64(key) & (NSHARD - 1));
}

static void global_init(GlobalState *G, size_t n_radii, double *radii)
{
    memset(G, 0, sizeof(*G));
    G->n_radii = n_radii;
    G->radii = radii;
    G->slot_cap = 1 << 16;
    G->slot = (int64_t *)xmalloc(G->slot_cap * sizeof(int64_t));
    for (size_t i = 0; i < G->slot_cap; i++) G->slot[i] = -1;
    G->pairs_cap = 1 << 12;
    G->keys = (uint64_t *)xmalloc(G->pairs_cap * sizeof(uint64_t));
    G->real_counts = (int64_t *)xcalloc(G->pairs_cap * n_radii, sizeof(int64_t));
    G->null_sum = (double *)xcalloc(G->pairs_cap * n_radii, sizeof(double));
    G->null_sumsq = (double *)xcalloc(G->pairs_cap * n_radii, sizeof(double));
    G->extreme = (int32_t *)xcalloc(G->pairs_cap * n_radii, sizeof(int32_t));
    G->perm_counts = (int64_t *)xcalloc(G->pairs_cap * n_radii, sizeof(int64_t));
    for (int s = 0; s < NSHARD; s++) mutex_init(&G->shards[s]);
}

static void global_rebuild_slot(GlobalState *G)
{
    size_t cap = 1 << 16;
    while (cap < G->n_pairs * 2) cap *= 2;
    free(G->slot);
    G->slot = (int64_t *)xmalloc(cap * sizeof(int64_t));
    for (size_t i = 0; i < cap; i++) G->slot[i] = -1;
    G->slot_cap = cap;
    for (size_t i = 0; i < G->n_pairs; i++) {
        size_t pos = (size_t)(mix64(G->keys[i]) & (cap - 1));
        while (G->slot[pos] >= 0) pos = (pos + 1) & (cap - 1);
        G->slot[pos] = (int64_t)i;
    }
}

static int64_t pair_find(const GlobalState *G, uint64_t key)
{
    size_t pos = (size_t)(mix64(key) & (G->slot_cap - 1));
    while (G->slot[pos] >= 0) {
        if (G->keys[G->slot[pos]] == key) return G->slot[pos];
        pos = (pos + 1) & (G->slot_cap - 1);
    }
    return -1;
}

/* pair-file 模式：把 keys 重排成「请求列表顺序」，真实计数全为 0 的对也保留一行。
 * 已有计数按 key 搬过去，其余补 0。 */
static void global_force_keys(GlobalState *G, const uint64_t *forced, size_t n_forced)
{
    size_t nr = G->n_radii;
    size_t n_old = G->n_pairs;

    size_t need = n_forced > n_old ? n_forced : n_old;
    if (need + 1 > G->pairs_cap) {
        size_t new_cap = G->pairs_cap;
        while (new_cap < need + 1) new_cap *= 2;
        size_t grow = (new_cap - G->pairs_cap) * nr;
        G->keys = (uint64_t *)xrealloc(G->keys, new_cap * sizeof(uint64_t));
        G->real_counts = (int64_t *)xrealloc(G->real_counts, new_cap * nr * sizeof(int64_t));
        G->null_sum = (double *)xrealloc(G->null_sum, new_cap * nr * sizeof(double));
        G->null_sumsq = (double *)xrealloc(G->null_sumsq, new_cap * nr * sizeof(double));
        G->extreme = (int32_t *)xrealloc(G->extreme, new_cap * nr * sizeof(int32_t));
        G->perm_counts = (int64_t *)xrealloc(G->perm_counts, new_cap * nr * sizeof(int64_t));
        memset(G->real_counts + G->pairs_cap * nr, 0, grow * sizeof(int64_t));
        memset(G->null_sum + G->pairs_cap * nr, 0, grow * sizeof(double));
        memset(G->null_sumsq + G->pairs_cap * nr, 0, grow * sizeof(double));
        memset(G->extreme + G->pairs_cap * nr, 0, grow * sizeof(int32_t));
        memset(G->perm_counts + G->pairs_cap * nr, 0, grow * sizeof(int64_t));
        G->pairs_cap = new_cap;
    }

    int64_t *old_real = (int64_t *)xmalloc((n_old ? n_old : 1) * nr * sizeof(int64_t));
    uint64_t *old_keys = (uint64_t *)xmalloc((n_old ? n_old : 1) * sizeof(uint64_t));
    memcpy(old_real, G->real_counts, n_old * nr * sizeof(int64_t));
    memcpy(old_keys, G->keys, n_old * sizeof(uint64_t));

    memset(G->real_counts, 0, n_forced * nr * sizeof(int64_t));
    memset(G->null_sum, 0, n_forced * nr * sizeof(double));
    memset(G->null_sumsq, 0, n_forced * nr * sizeof(double));
    memset(G->extreme, 0, n_forced * nr * sizeof(int32_t));
    memset(G->perm_counts, 0, n_forced * nr * sizeof(int64_t));

    for (size_t i = 0; i < n_forced; i++) {
        G->keys[i] = forced[i];
        for (size_t j = 0; j < n_old; j++) {
            if (old_keys[j] == forced[i]) {
                memcpy(G->real_counts + i * nr, old_real + j * nr, nr * sizeof(int64_t));
                break;
            }
        }
    }

    G->n_pairs = n_forced;
    global_rebuild_slot(G);

    free(old_real);
    free(old_keys);
}

/* 仅在真实计数阶段（单线程）调用 */
static int64_t pair_get_or_add(GlobalState *G, uint64_t key)
{
    if ((G->n_pairs + 1) * 2 > G->slot_cap) {
        size_t cap = G->slot_cap;
        while (cap < (G->n_pairs + 1) * 2) cap *= 2;
        global_rebuild_slot(G);
        (void)cap;
    }

    size_t pos = (size_t)(mix64(key) & (G->slot_cap - 1));
    while (G->slot[pos] >= 0) {
        if (G->keys[G->slot[pos]] == key) return G->slot[pos];
        pos = (pos + 1) & (G->slot_cap - 1);
    }

    if (G->n_pairs == G->pairs_cap) {
        size_t new_cap = G->pairs_cap * 2;
        size_t nr = G->n_radii;
        size_t grow = (new_cap - G->pairs_cap) * nr;
        G->keys = (uint64_t *)xrealloc(G->keys, new_cap * sizeof(uint64_t));
        G->real_counts = (int64_t *)xrealloc(G->real_counts, new_cap * nr * sizeof(int64_t));
        G->null_sum = (double *)xrealloc(G->null_sum, new_cap * nr * sizeof(double));
        G->null_sumsq = (double *)xrealloc(G->null_sumsq, new_cap * nr * sizeof(double));
        G->extreme = (int32_t *)xrealloc(G->extreme, new_cap * nr * sizeof(int32_t));
        G->perm_counts = (int64_t *)xrealloc(G->perm_counts, new_cap * nr * sizeof(int64_t));
        memset(G->real_counts + G->pairs_cap * nr, 0, grow * sizeof(int64_t));
        memset(G->null_sum + G->pairs_cap * nr, 0, grow * sizeof(double));
        memset(G->null_sumsq + G->pairs_cap * nr, 0, grow * sizeof(double));
        memset(G->extreme + G->pairs_cap * nr, 0, grow * sizeof(int32_t));
        memset(G->perm_counts + G->pairs_cap * nr, 0, grow * sizeof(int64_t));
        G->pairs_cap = new_cap;
    }

    int64_t row = (int64_t)G->n_pairs;
    G->keys[G->n_pairs++] = key;
    G->slot[pos] = row;
    return row;
}

/* ============================================================
 * 8. Worker：单个 tile 的计数
 * ============================================================ */

struct PermCtx;

typedef struct {
    float *ex, *ey;
    int32_t *eg;
    size_t n_exp, exp_cap;

    size_t *cell_start;
    size_t cell_start_cap;
    size_t *cell_items;
    size_t cell_items_cap;

    int32_t *gene_row;
    int32_t *touched;
    size_t n_touched;

    int32_t *gene_head;
    int32_t *touched_head;
    size_t n_touched_head;
    uint32_t *core_next;
    size_t core_cap;

    int32_t *row_obs, *row_ref;
    int64_t *row_counts;
    size_t n_rows, rows_cap;

    uint32_t *row_shard;
    size_t *shard_count, *shard_offset, *row_sorted;

    struct PermCtx *ctx;

    /* 目标基因对过滤（NULL = 计算全部基因对） */
    const uint8_t *target_gene_mask;
    const PairSet *target_pairs;
    size_t n_valid_genes;
} Worker;

static void worker_init(Worker *w, size_t n_valid_genes, size_t n_radii)
{
    memset(w, 0, sizeof(*w));
    size_t ng = n_valid_genes ? n_valid_genes : 1;
    w->gene_row = (int32_t *)xmalloc(ng * sizeof(int32_t));
    for (size_t i = 0; i < ng; i++) w->gene_row[i] = -1;
    w->touched = (int32_t *)xmalloc(ng * sizeof(int32_t));
    w->gene_head = (int32_t *)xmalloc(ng * sizeof(int32_t));
    for (size_t i = 0; i < ng; i++) w->gene_head[i] = -1;
    w->touched_head = (int32_t *)xmalloc(ng * sizeof(int32_t));
    w->rows_cap = 4096;
    w->row_obs = (int32_t *)xmalloc(w->rows_cap * sizeof(int32_t));
    w->row_ref = (int32_t *)xmalloc(w->rows_cap * sizeof(int32_t));
    w->row_counts = (int64_t *)xmalloc(w->rows_cap * n_radii * sizeof(int64_t));
    w->row_shard = (uint32_t *)xmalloc(w->rows_cap * sizeof(uint32_t));
    w->row_sorted = (size_t *)xmalloc(w->rows_cap * sizeof(size_t));
    w->shard_count = (size_t *)xmalloc((NSHARD + 1) * sizeof(size_t));
    w->shard_offset = (size_t *)xmalloc(NSHARD * sizeof(size_t));
}

static void worker_free(Worker *w)
{
    free(w->ex); free(w->ey); free(w->eg);
    free(w->cell_start); free(w->cell_items);
    free(w->gene_row); free(w->touched);
    free(w->gene_head); free(w->touched_head);
    free(w->core_next);
    free(w->row_obs); free(w->row_ref); free(w->row_counts);
    free(w->row_shard); free(w->row_sorted);
    free(w->shard_count); free(w->shard_offset);
}

static void apply_row(GlobalState *G, Worker *w, size_t r, int is_real)
{
    size_t nr = G->n_radii;
    const int64_t *src = w->row_counts + r * nr;
    uint64_t key = ((uint64_t)(uint32_t)w->row_obs[r] << 32) | (uint32_t)w->row_ref[r];

    if (is_real) {
        int64_t row = pair_get_or_add(G, key);
        int64_t *dst = G->real_counts + (size_t)row * nr;
        int64_t run = 0;
        for (size_t b = 0; b < nr; b++) { run += src[b]; dst[b] += run; }
    } else {
        /* 置换阶段：只把「本 tile 的部分计数」累加进临时矩阵。
         * extreme 判定必须等整轮置换全部 tile 合并完成后再做，
         * 否则拿单个 tile 的部分计数去和全局 real 比较会得到错误结果。 */
        int64_t row = pair_find(G, key);
        if (row < 0) return;
        int64_t *pc = G->perm_counts + (size_t)row * nr;
        int64_t run = 0;
        for (size_t b = 0; b < nr; b++) { run += src[b]; pc[b] += run; }
    }
}

/* 一个 permutation 全部 tile 处理完后统一结算：更新 null 统计量与 extreme，并清零临时矩阵 */
static void commit_permutation(GlobalState *G)
{
    size_t nr = G->n_radii;
    for (size_t row = 0; row < G->n_pairs; row++) {
        int64_t *pc = G->perm_counts + row * nr;
        const int64_t *real = G->real_counts + row * nr;
        double *ns = G->null_sum + row * nr;
        double *nsq = G->null_sumsq + row * nr;
        int32_t *ex = G->extreme + row * nr;
        for (size_t b = 0; b < nr; b++) {
            double c = (double)pc[b];
            ns[b] += c;
            nsq[b] += c * c;
            ex[b] += (pc[b] >= real[b]) ? 1 : 0;
            pc[b] = 0;
        }
    }
}

static void flush_rows(GlobalState *G, Worker *w, int is_real)
{
    size_t n = w->n_rows;
    if (n == 0) return;

    memset(w->shard_count, 0, (NSHARD + 1) * sizeof(size_t));
    for (size_t r = 0; r < n; r++) {
        uint32_t s = shard_of(w->row_obs[r], w->row_ref[r]);
        w->row_shard[r] = s;
        w->shard_count[s + 1]++;
    }
    for (int s = 0; s < NSHARD; s++) w->shard_count[s + 1] += w->shard_count[s];
    memcpy(w->shard_offset, w->shard_count, NSHARD * sizeof(size_t));
    for (size_t r = 0; r < n; r++)
        w->row_sorted[w->shard_offset[w->row_shard[r]]++] = r;

    for (int s = 0; s < NSHARD; s++) {
        size_t b = w->shard_count[s], e = w->shard_count[s + 1];
        if (b == e) continue;
        if (!is_real) mutex_lock(&G->shards[s]);
        for (size_t k = b; k < e; k++) apply_row(G, w, w->row_sorted[k], is_real);
        if (!is_real) mutex_unlock(&G->shards[s]);
    }

    for (size_t i = 0; i < w->n_touched; i++) w->gene_row[w->touched[i]] = -1;
    w->n_touched = 0;
    w->n_rows = 0;
}

static void rows_reserve(Worker *w, size_t n_radii)
{
    if (w->n_rows < w->rows_cap) return;
    size_t new_cap = w->rows_cap * 2;
    w->row_obs = (int32_t *)xrealloc(w->row_obs, new_cap * sizeof(int32_t));
    w->row_ref = (int32_t *)xrealloc(w->row_ref, new_cap * sizeof(int32_t));
    w->row_counts = (int64_t *)xrealloc(w->row_counts, new_cap * n_radii * sizeof(int64_t));
    w->row_shard = (uint32_t *)xrealloc(w->row_shard, new_cap * sizeof(uint32_t));
    w->row_sorted = (size_t *)xrealloc(w->row_sorted, new_cap * sizeof(size_t));
    w->rows_cap = new_cap;
}

static void process_tile(GlobalState *G, Worker *w, const TileSet *ts, const Tile *t,
                         const int32_t *gene_ids, const float *x, const float *y,
                         int tile_size, double max_radius, int is_real)
{
    size_t nr = G->n_radii;
    const double *radii = G->radii;
    double r2 = max_radius * max_radius;

    /* ---------- 1. 收集外扩矩形内的点 ---------- */
    double ex_min = (double)t->tx * tile_size - max_radius;
    double ex_max = (double)(t->tx + 1) * tile_size + max_radius;
    double ey_min = (double)t->ty * tile_size - max_radius;
    double ey_max = (double)(t->ty + 1) * tile_size + max_radius;

    int64_t reach = (int64_t)ceil(max_radius / (double)tile_size);
    if (reach < 0) reach = 0;

    size_t need = 0;
    for (int64_t dty = -reach; dty <= reach; dty++)
        for (int64_t dtx = -reach; dtx <= reach; dtx++) {
            size_t k = tile_lookup(ts, t->tx + dtx, t->ty + dty);
            if (k != (size_t)-1) need += ts->tiles[k].end - ts->tiles[k].start;
        }
    if (need == 0) return;

    if (need > w->exp_cap) {
        w->exp_cap = need + need / 2 + 1024;
        w->ex = (float *)xrealloc(w->ex, w->exp_cap * sizeof(float));
        w->ey = (float *)xrealloc(w->ey, w->exp_cap * sizeof(float));
        w->eg = (int32_t *)xrealloc(w->eg, w->exp_cap * sizeof(int32_t));
    }

    size_t n_exp = 0;
    float minx = 0, maxx = 0, miny = 0, maxy = 0;
    for (int64_t dty = -reach; dty <= reach; dty++) {
        for (int64_t dtx = -reach; dtx <= reach; dtx++) {
            size_t k = tile_lookup(ts, t->tx + dtx, t->ty + dty);
            if (k == (size_t)-1) continue;
            const Tile *nb = &ts->tiles[k];
            for (size_t p = nb->start; p < nb->end; p++) {
                uint32_t idx = ts->order[p];
                double px = (double)x[idx], py = (double)y[idx];
                if (px < ex_min || px >= ex_max || py < ey_min || py >= ey_max) continue;
                /* 目标基因过滤：非目标基因永远不会被计入 reference，提前剔除 */
                if (w->target_gene_mask) {
                    int32_t g = gene_ids[idx];
                    if (g < 0 || !w->target_gene_mask[g]) continue;
                }
                if (n_exp == 0) { minx = maxx = x[idx]; miny = maxy = y[idx]; }
                else {
                    if (x[idx] < minx) minx = x[idx];
                    if (x[idx] > maxx) maxx = x[idx];
                    if (y[idx] < miny) miny = y[idx];
                    if (y[idx] > maxy) maxy = y[idx];
                }
                w->ex[n_exp] = x[idx];
                w->ey[n_exp] = y[idx];
                w->eg[n_exp] = gene_ids[idx];
                n_exp++;
            }
        }
    }
    if (n_exp == 0) return;
    w->n_exp = n_exp;

    /* ---------- 2. 网格（cell = max_radius，过疏时放大以限制格子数） ---------- */
    double cell = max_radius > 0 ? max_radius : 1.0;
    double span_x = (double)maxx - (double)minx;
    double span_y = (double)maxy - (double)miny;
    size_t gw = (size_t)floor(span_x / cell) + 1;
    size_t gh = (size_t)floor(span_y / cell) + 1;
    double cell_budget = 8.0 * (double)n_exp + 4096.0;
    if ((double)gw * (double)gh > cell_budget) {
        double area = (span_x + cell) * (span_y + cell);
        double c2 = sqrt(area / cell_budget);
        if (c2 > cell) cell = c2;
        gw = (size_t)floor(span_x / cell) + 1;
        gh = (size_t)floor(span_y / cell) + 1;
    }
    size_t n_cells = gw * gh;

    if (n_cells + 1 > w->cell_start_cap) {
        w->cell_start_cap = n_cells + 1 + n_cells / 2;
        w->cell_start = (size_t *)xrealloc(w->cell_start, w->cell_start_cap * sizeof(size_t));
    }
    if (n_exp > w->cell_items_cap) {
        w->cell_items_cap = n_exp + n_exp / 2;
        w->cell_items = (size_t *)xrealloc(w->cell_items, w->cell_items_cap * sizeof(size_t));
    }
    memset(w->cell_start, 0, (n_cells + 1) * sizeof(size_t));

    size_t *cursor = (size_t *)xmalloc(n_cells * sizeof(size_t));
    for (size_t i = 0; i < n_exp; i++) {
        size_t cx = (size_t)floor(((double)w->ex[i] - (double)minx) / cell);
        size_t cy = (size_t)floor(((double)w->ey[i] - (double)miny) / cell);
        if (cx >= gw) cx = gw - 1;
        if (cy >= gh) cy = gh - 1;
        w->cell_start[cy * gw + cx + 1]++;
    }
    for (size_t c = 0; c < n_cells; c++) w->cell_start[c + 1] += w->cell_start[c];
    memcpy(cursor, w->cell_start, n_cells * sizeof(size_t));
    for (size_t i = 0; i < n_exp; i++) {
        size_t cx = (size_t)floor(((double)w->ex[i] - (double)minx) / cell);
        size_t cy = (size_t)floor(((double)w->ey[i] - (double)miny) / cell);
        if (cx >= gw) cx = gw - 1;
        if (cy >= gh) cy = gh - 1;
        w->cell_items[cursor[cy * gw + cx]++] = i;
    }
    free(cursor);

    /* ---------- 3. core 点按 obs gene 分组（链表） ---------- */
    size_t n_core = t->end - t->start;
    if (n_core > w->core_cap) {
        w->core_cap = n_core + n_core / 2;
        w->core_next = (uint32_t *)xrealloc(w->core_next, w->core_cap * sizeof(uint32_t));
    }
    w->n_touched_head = 0;
    for (size_t p = t->start; p < t->end; p++) {
        uint32_t idx = ts->order[p];
        int32_t g = gene_ids[idx];
        if (g < 0) continue;
        /* 目标基因过滤：非目标基因不会成为 observe */
        if (w->target_gene_mask && !w->target_gene_mask[g]) continue;
        size_t slot = p - t->start;
        if (w->gene_head[g] < 0) {
            w->touched_head[w->n_touched_head++] = g;
            w->core_next[slot] = UINT32_MAX;
        } else {
            w->core_next[slot] = (uint32_t)w->gene_head[g];
        }
        w->gene_head[g] = (int32_t)slot;
    }

    /* ---------- 4. 逐个 obs gene 组统计 ---------- */
    for (size_t gi = 0; gi < w->n_touched_head; gi++) {
        int32_t obs = w->touched_head[gi];
        int32_t cur = w->gene_head[obs];

        for (size_t i = 0; i < w->n_touched; i++) w->gene_row[w->touched[i]] = -1;
        w->n_touched = 0;

        while (cur != (int32_t)UINT32_MAX) {
            uint32_t idx = ts->order[t->start + (size_t)cur];
            float cxf = x[idx], cyf = y[idx];
            double cx = (double)cxf, cy = (double)cyf;

            long long cx0 = (long long)floor((cx - max_radius - (double)minx) / cell);
            long long cx1 = (long long)floor((cx + max_radius - (double)minx) / cell);
            long long cy0 = (long long)floor((cy - max_radius - (double)miny) / cell);
            long long cy1 = (long long)floor((cy + max_radius - (double)miny) / cell);
            if (cx0 < 0) cx0 = 0;
            if (cy0 < 0) cy0 = 0;
            if (cx1 >= (long long)gw) cx1 = (long long)gw - 1;
            if (cy1 >= (long long)gh) cy1 = (long long)gh - 1;

            for (long long gy = cy0; gy <= cy1; gy++) {
                for (long long gx = cx0; gx <= cx1; gx++) {
                    size_t c = (size_t)gy * gw + (size_t)gx;
                    size_t b0 = w->cell_start[c], b1 = w->cell_start[c + 1];
                    for (size_t k = b0; k < b1; k++) {
                        size_t j = w->cell_items[k];
                        int32_t ref = w->eg[j];
                        if (ref < 0) continue;

                        /* 只保留目标基因对 */
                        if (w->target_pairs) {
                            uint64_t pid = (uint64_t)(uint32_t)obs * (uint64_t)w->n_valid_genes
                                         + (uint64_t)(uint32_t)ref;
                            if (!pairset_has(w->target_pairs, pid)) continue;
                        }

                        /* 与 scipy cKDTree 一致：双精度平方距离 <= r^2 */
                        double ddx = (double)w->ex[j] - cx;
                        double ddy = (double)w->ey[j] - cy;
                        double d2 = ddx * ddx;
                        d2 += ddy * ddy;
                        if (d2 > r2) continue;

                        /* 桶 = 第一个 >= 距离的半径（float32 距离，与 numpy 一致） */
                        float fdx = w->ex[j] - cxf;
                        float fdy = w->ey[j] - cyf;
                        float fd = sqrtf(fdx * fdx + fdy * fdy);
                        size_t bucket = 0;
                        while (bucket < nr && radii[bucket] < (double)fd) bucket++;
                        if (bucket >= nr) continue;

                        int32_t row = w->gene_row[ref];
                        if (row < 0) {
                            rows_reserve(w, nr);
                            row = (int32_t)w->n_rows++;
                            w->row_obs[row] = obs;
                            w->row_ref[row] = ref;
                            memset(w->row_counts + (size_t)row * nr, 0, nr * sizeof(int64_t));
                            w->gene_row[ref] = row;
                            w->touched[w->n_touched++] = ref;
                        }
                        w->row_counts[(size_t)row * nr + bucket]++;

                        if (w->n_rows >= FLUSH_ROWS) flush_rows(G, w, is_real);
                    }
                }
            }
            cur = (int32_t)w->core_next[cur];
        }
    }

    for (size_t i = 0; i < w->n_touched_head; i++) w->gene_head[w->touched_head[i]] = -1;
    w->n_touched_head = 0;

    flush_rows(G, w, is_real);
}

/* ============================================================
 * 9. 并行执行
 * ============================================================ */

typedef struct PermCtx {
    GlobalState *G;
    const TileSet *ts;
    const int32_t *gene_ids;
    const float *x, *y;
    int tile_size;
    double max_radius;
    size_t next_tile;
    mutex_t lock;
} PermCtx;

static void perm_worker(void *arg)
{
    Worker *w = (Worker *)arg;
    PermCtx *ctx = w->ctx;
    for (;;) {
        mutex_lock(&ctx->lock);
        size_t t = ctx->next_tile++;
        mutex_unlock(&ctx->lock);
        if (t >= ctx->ts->n) break;
        process_tile(ctx->G, w, ctx->ts, &ctx->ts->tiles[t], ctx->gene_ids,
                     ctx->x, ctx->y, ctx->tile_size, ctx->max_radius, 0);
    }
}

/* ============================================================
 * 10. 置换生成
 * ============================================================ */

typedef struct {
    size_t n_types;
    uint32_t **idx;
    size_t *count;
} CellTypeIndex;

static void build_celltype_index(CellTypeIndex *ct, const int32_t *cell_type, size_t n)
{
    ct->n_types = 0; ct->idx = NULL; ct->count = NULL;
    if (n == 0) return;

    int32_t max_id = 0;
    for (size_t i = 0; i < n; i++) if (cell_type[i] > max_id) max_id = cell_type[i];
    size_t nt = (size_t)max_id + 1;

    ct->n_types = nt;
    ct->count = (size_t *)xcalloc(nt, sizeof(size_t));
    for (size_t i = 0; i < n; i++) ct->count[cell_type[i]]++;

    ct->idx = (uint32_t **)xcalloc(nt, sizeof(uint32_t *));
    for (size_t t = 0; t < nt; t++)
        ct->idx[t] = (uint32_t *)xmalloc((ct->count[t] ? ct->count[t] : 1) * sizeof(uint32_t));

    size_t *cursor = (size_t *)xcalloc(nt, sizeof(size_t));
    for (size_t i = 0; i < n; i++) {
        int32_t t = cell_type[i];
        ct->idx[t][cursor[t]++] = (uint32_t)i;
    }
    free(cursor);
}

static void make_permutation(int32_t *out, const int32_t *gene_ids, size_t n,
                             const CellTypeIndex *ct, int mode, uint64_t seed,
                             int32_t *scratch)
{
    pcg64_t rng;
    pcg64_init(&rng, seed);
    memcpy(out, gene_ids, n * sizeof(int32_t));

    if (mode == MODE_GLOBAL) {
        shuffle_int32(out, n, &rng);
    } else {
        for (size_t t = 0; t < ct->n_types; t++) {
            size_t cnt = ct->count[t];
            if (cnt <= 1) continue;   /* 与 numpy 版一致：<=1 时不消耗随机数 */
            for (size_t k = 0; k < cnt; k++) scratch[k] = out[ct->idx[t][k]];
            shuffle_int32(scratch, cnt, &rng);
            for (size_t k = 0; k < cnt; k++) out[ct->idx[t][k]] = scratch[k];
        }
    }
}

/* ============================================================
 * 11. 输出格式（与 Python repr 一致）
 * ============================================================ */

/* 复刻 numpy 的 pairwise summation（double）。
 * np.trapezoid 内部用 (d*(y1+y0)/2).sum()，sum() 对连续 double 数组走
 * 成对求和，顺序与普通循环累加不同，会在末位产生 ULP 级差异。
 * 这里按 numpy 的算法（8 路累加 + 树形归并 + 尾部顺序累加）实现。 */
static double numpy_sum(const double *a, size_t n)
{
    if (n < 8) {
        double res = 0.0;
        for (size_t i = 0; i < n; i++) res += a[i];
        return res;
    }

    /* numpy 的 PW_BLOCKSIZE 对 double 是 128；n <= 128 时走单块分支 */
    if (n <= 128) {
        double r[8];
        for (int k = 0; k < 8; k++) r[k] = a[k];
        size_t i = 8;
        size_t stop = n - (n % 8);
        for (; i < stop; i += 8)
            for (int k = 0; k < 8; k++) r[k] += a[i + (size_t)k];
        double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for (; i < n; i++) res += a[i];
        return res;
    }

    /* n > 128：numpy 递归二分 */
    size_t half = n / 2;
    half -= half % 8;   /* 对齐到 8 的倍数，保持与 numpy 一致 */
    if (half == 0) half = n / 2;
    return numpy_sum(a, half) + numpy_sum(a + half, n - half);
}

static void format_double(char *buf, size_t bufsize, double v)
{
    if (isnan(v)) { snprintf(buf, bufsize, "nan"); return; }
    if (isinf(v)) { snprintf(buf, bufsize, v > 0 ? "inf" : "-inf"); return; }
    if (v == 0.0) { snprintf(buf, bufsize, signbit(v) ? "-0.0" : "0.0"); return; }

    int neg = v < 0;
    double a = neg ? -v : v;

    char tmp[64];
    int p;
    for (p = 1; p <= 17; p++) {
        snprintf(tmp, sizeof tmp, "%.*e", p - 1, a);
        if (strtod(tmp, NULL) == a) break;
    }
    if (p > 17) p = 17;

    char digits[32];
    int nd = 0;
    const char *s = tmp;
    while (*s && *s != 'e') {
        if (*s >= '0' && *s <= '9') digits[nd++] = *s;
        s++;
    }
    digits[nd] = '\0';
    int exp10 = atoi(s + 1);
    while (nd > 1 && digits[nd - 1] == '0') { nd--; digits[nd] = '\0'; }

    int decpt = exp10 + 1;
    char out[64];
    int oi = 0;
    if (neg) out[oi++] = '-';

    if (decpt > 16 || decpt < -3) {
        out[oi++] = digits[0];
        if (nd > 1) {
            out[oi++] = '.';
            memcpy(out + oi, digits + 1, (size_t)(nd - 1));
            oi += nd - 1;
        }
        out[oi++] = 'e';
        int e = decpt - 1;
        if (e < 0) { out[oi++] = '-'; e = -e; } else out[oi++] = '+';
        if (e < 10) out[oi++] = '0';
        char eb[8];
        int ei = 0;
        if (e == 0) eb[ei++] = '0';
        while (e > 0) { eb[ei++] = (char)('0' + e % 10); e /= 10; }
        while (ei > 0) out[oi++] = eb[--ei];
    } else if (decpt <= 0) {
        out[oi++] = '0';
        out[oi++] = '.';
        for (int i = 0; i < -decpt; i++) out[oi++] = '0';
        memcpy(out + oi, digits, (size_t)nd);
        oi += nd;
    } else if (decpt >= nd) {
        memcpy(out + oi, digits, (size_t)nd);
        oi += nd;
        for (int i = 0; i < decpt - nd; i++) out[oi++] = '0';
        out[oi++] = '.';
        out[oi++] = '0';
    } else {
        memcpy(out + oi, digits, (size_t)decpt);
        oi += decpt;
        out[oi++] = '.';
        memcpy(out + oi, digits + decpt, (size_t)(nd - decpt));
        oi += nd - decpt;
    }
    out[oi] = '\0';
    snprintf(buf, bufsize, "%s", out);
}

/* ============================================================
 * 12. checkpoint
 * ============================================================ */

#define CKPT_MAGIC "CLSCORE1"
#define CKPT_VERSION 1

static uint64_t fnv1a_update(uint64_t h, const void *data, size_t len)
{
    const unsigned char *p = (const unsigned char *)data;
    for (size_t i = 0; i < len; i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}

static uint64_t fnv1a_u64(uint64_t h, uint64_t v) { return fnv1a_update(h, &v, sizeof(v)); }

static uint64_t fnv1a_str(uint64_t h, const char *s)
{
    h = fnv1a_update(h, s, strlen(s));
    return fnv1a_u64(h, 0xFF);
}

static void save_checkpoint(const char *path, const GlobalState *G, uint64_t fingerprint,
                            uint64_t n_done)
{
    char *tmp = (char *)xmalloc(strlen(path) + 16);
    sprintf(tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "wb");
    if (!f) die("cannot write checkpoint");

    uint32_t ver = CKPT_VERSION;
    uint32_t nr = (uint32_t)G->n_radii;
    uint64_t np = (uint64_t)G->n_pairs;

    fwrite(CKPT_MAGIC, 1, 8, f);
    fwrite(&ver, sizeof(ver), 1, f);
    fwrite(&nr, sizeof(nr), 1, f);
    fwrite(&np, sizeof(np), 1, f);
    fwrite(&n_done, sizeof(n_done), 1, f);
    fwrite(&fingerprint, sizeof(fingerprint), 1, f);

    fwrite(G->keys, sizeof(uint64_t), G->n_pairs, f);
    fwrite(G->real_counts, sizeof(int64_t), G->n_pairs * G->n_radii, f);
    fwrite(G->null_sum, sizeof(double), G->n_pairs * G->n_radii, f);
    fwrite(G->null_sumsq, sizeof(double), G->n_pairs * G->n_radii, f);
    fwrite(G->extreme, sizeof(int32_t), G->n_pairs * G->n_radii, f);

    fflush(f);
    sync_file(f);
    fclose(f);
    if (replace_file(tmp, path) != 0) die("cannot finalize checkpoint");
    free(tmp);
}

static int load_checkpoint(const char *path, GlobalState *G, uint64_t fingerprint,
                           size_t n_radii, uint64_t *n_done_out)
{
    FILE *f = fopen(path, "rb");
    if (!f) return 0;

    char magic[8];
    uint32_t ver = 0, nr = 0;
    uint64_t np = 0, n_done = 0, fp = 0;

    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, CKPT_MAGIC, 8) != 0) { fclose(f); return 0; }
    if (fread(&ver, sizeof(ver), 1, f) != 1 || ver != CKPT_VERSION) { fclose(f); return 0; }
    if (fread(&nr, sizeof(nr), 1, f) != 1 || nr != (uint32_t)n_radii) { fclose(f); return 0; }
    if (fread(&np, sizeof(np), 1, f) != 1) { fclose(f); return 0; }
    if (fread(&n_done, sizeof(n_done), 1, f) != 1) { fclose(f); return 0; }
    if (fread(&fp, sizeof(fp), 1, f) != 1 || fp != fingerprint) { fclose(f); return 0; }

    size_t npairs = (size_t)np;
    if (npairs > G->pairs_cap) {
        size_t new_cap = G->pairs_cap;
        while (new_cap < npairs) new_cap *= 2;
        size_t n = G->n_radii;
        G->keys = (uint64_t *)xrealloc(G->keys, new_cap * sizeof(uint64_t));
        G->real_counts = (int64_t *)xrealloc(G->real_counts, new_cap * n * sizeof(int64_t));
        G->null_sum = (double *)xrealloc(G->null_sum, new_cap * n * sizeof(double));
        G->null_sumsq = (double *)xrealloc(G->null_sumsq, new_cap * n * sizeof(double));
        G->extreme = (int32_t *)xrealloc(G->extreme, new_cap * n * sizeof(int32_t));
        G->perm_counts = (int64_t *)xrealloc(G->perm_counts, new_cap * n * sizeof(int64_t));
        memset(G->perm_counts, 0, new_cap * n * sizeof(int64_t));
        G->pairs_cap = new_cap;
    }

    int ok = 1;
    ok &= fread(G->keys, sizeof(uint64_t), npairs, f) == npairs;
    ok &= fread(G->real_counts, sizeof(int64_t), npairs * n_radii, f) == npairs * n_radii;
    ok &= fread(G->null_sum, sizeof(double), npairs * n_radii, f) == npairs * n_radii;
    ok &= fread(G->null_sumsq, sizeof(double), npairs * n_radii, f) == npairs * n_radii;
    ok &= fread(G->extreme, sizeof(int32_t), npairs * n_radii, f) == npairs * n_radii;
    fclose(f);
    if (!ok) return 0;

    G->n_pairs = npairs;
    global_rebuild_slot(G);
    *n_done_out = n_done;
    return 1;
}

/* ============================================================
 * 13. 主流程
 * ============================================================ */

static volatile sig_atomic_t g_stop = 0;
static volatile sig_atomic_t g_signals = 0;

static void on_signal(int sig)
{
    (void)sig;
    g_signals++;
    if (g_signals == 1) {
        g_stop = 1;
        fprintf(stderr, "\n[interrupt] 收到中断信号：等当前 permutation 完成后保存 checkpoint 并退出"
                        "（再按一次强制退出）\n");
    } else {
        signal(SIGINT, SIG_DFL);
        raise(SIGINT);
    }
}

typedef struct { uint64_t key; size_t row; } KeyRow;

static int cmp_keyrow(const void *a, const void *b)
{
    uint64_t ka = ((const KeyRow *)a)->key, kb = ((const KeyRow *)b)->key;
    return (ka < kb) ? -1 : (ka > kb ? 1 : 0);
}

int main(int argc, char **argv)
{
    Options opt = parse_args(argc, argv);

    signal(SIGINT, on_signal);
#ifdef SIGTERM
    signal(SIGTERM, on_signal);
#endif

    /* ---------- 半径（与 numpy arange 一致） ---------- */
    double stop = opt.max_radius + opt.radius_step * 0.5;
    size_t n_radii = (size_t)ceil(stop / opt.radius_step);
    if (n_radii == 0) n_radii = 1;
    double *radii = (double *)xmalloc(n_radii * sizeof(double));
    for (size_t i = 0; i < n_radii; i++) radii[i] = opt.radius_step * (double)i;

    const char *ckpt_dir = opt.checkpoint_dir;
    char *ckpt_dir_owned = NULL;
    if (!ckpt_dir) {
        /* 默认放在 --output 所在目录 */
        const char *s1 = strrchr(opt.output_file, '/');
        const char *s2 = strrchr(opt.output_file, '\\');
        const char *s = s1;
        if (s2 && (!s || s2 > s)) s = s2;
        if (s) {
            size_t len = (size_t)(s - opt.output_file);
            ckpt_dir_owned = (char *)xmalloc(len + 1);
            memcpy(ckpt_dir_owned, opt.output_file, len);
            ckpt_dir_owned[len] = '\0';
        } else {
            ckpt_dir_owned = xstrdup(".");
        }
        ckpt_dir = ckpt_dir_owned;
    }
    mkdir_p(ckpt_dir);

    const char *out_base = opt.output_file;
    {
        const char *s1 = strrchr(opt.output_file, '/');
        const char *s2 = strrchr(opt.output_file, '\\');
        const char *s = s1;
        if (s2 && (!s || s2 > s)) s = s2;
        if (s) out_base = s + 1;
    }
    char *stem = xstrdup(out_base);
    char *dot = strrchr(stem, '.');
    if (dot) *dot = '\0';
    char *ckpt_path = (char *)xmalloc(strlen(ckpt_dir) + strlen(stem) + 32);
    sprintf(ckpt_path, "%s/%s.clscore.ckpt.bin", ckpt_dir, stem);

    printf("SELECT_CELL: %d type(s)\n", opt.n_select_cell);
    printf("Loading transcript data...\n");
    fflush(stdout);

    Points P;
    memset(&P, 0, sizeof(P));
    StrMap genes, cells;
    strmap_init(&genes);
    strmap_init(&cells);
    load_transcripts(&opt, &P, &genes, &cells);

    size_t N = P.n;
    printf("Total transcripts: %zu\n", N);
    printf("Cell types: %zu\n", cells.n);

    /* ---------- 基因编码与低丰度过滤 ---------- */
    size_t *gene_o2n = NULL, *gene_n2o = NULL;
    sorted_order(&genes, &gene_o2n, &gene_n2o);
    size_t n_genes_total = genes.n;
    printf("Total genes: %zu\n", n_genes_total);

    size_t *gene_counts = (size_t *)xcalloc(n_genes_total ? n_genes_total : 1, sizeof(size_t));
    for (size_t i = 0; i < N; i++) gene_counts[gene_o2n[P.gene_raw[i]]]++;

    char **valid_genes = (char **)xmalloc((n_genes_total ? n_genes_total : 1) * sizeof(char *));
    int32_t *compact_map = (int32_t *)xmalloc((n_genes_total ? n_genes_total : 1) * sizeof(int32_t));
    size_t n_valid_genes = 0;
    for (size_t g = 0; g < n_genes_total; g++) {
        if (gene_counts[g] >= (size_t)opt.min_observe_count) {
            valid_genes[n_valid_genes] = genes.names[gene_n2o[g]];
            compact_map[g] = (int32_t)n_valid_genes;
            n_valid_genes++;
        } else {
            compact_map[g] = -1;
        }
    }
    printf("Genes passing minimum count: %zu\n", n_valid_genes);

    int32_t *gene_ids = (int32_t *)xmalloc((N ? N : 1) * sizeof(int32_t));
    for (size_t i = 0; i < N; i++) gene_ids[i] = compact_map[gene_o2n[P.gene_raw[i]]];

    size_t *cell_o2n = NULL, *cell_n2o = NULL;
    sorted_order(&cells, &cell_o2n, &cell_n2o);
    int32_t *cell_types = (int32_t *)xmalloc((N ? N : 1) * sizeof(int32_t));
    for (size_t i = 0; i < N; i++) cell_types[i] = (int32_t)cell_o2n[P.cell_raw[i]];

    CellTypeIndex ct;
    build_celltype_index(&ct, cell_types, N);

    /* ---------- 目标基因对（--pair-file） ---------- */
    uint8_t *target_gene_mask = NULL;
    PairSet target_pairs;
    pairset_init(&target_pairs);
    int have_target_pairs = 0;
    uint64_t *forced_keys = NULL;
    size_t n_forced = 0;

    if (opt.pair_file) {
        PairNames pn;
        memset(&pn, 0, sizeof(pn));
        load_pair_file(opt.pair_file, &pn);

        /* 名字 -> compact id（只在 valid_genes 里找） */
        StrMap valid_map;
        strmap_init(&valid_map);
        for (size_t g = 0; g < n_valid_genes; g++) strmap_get_or_add(&valid_map, valid_genes[g]);

        /* 校验 + 收集缺失基因 */
        char **missing = (char **)xmalloc((pn.n * 2 + 1) * sizeof(char *));
        size_t n_missing = 0;
        for (size_t i = 0; i < pn.n; i++) {
            if (strmap_find(&valid_map, pn.a[i]) == (size_t)-1) missing[n_missing++] = pn.a[i];
            if (strmap_find(&valid_map, pn.b[i]) == (size_t)-1) missing[n_missing++] = pn.b[i];
        }
        if (n_missing > 0) {
            fprintf(stderr, "ERROR: 以下基因不存在于输入数据，或未通过 --min-observe-count %d：",
                    opt.min_observe_count);
            for (size_t i = 0; i < n_missing; i++) fprintf(stderr, " %s", missing[i]);
            fprintf(stderr, "\n");
            return 1;
        }
        free(missing);

        /* 按请求顺序生成有序对，并自动补反向对、去重 */
        size_t cap = pn.n * 2;
        forced_keys = (uint64_t *)xmalloc((cap ? cap : 1) * sizeof(uint64_t));
        target_gene_mask = (uint8_t *)xcalloc(n_valid_genes ? n_valid_genes : 1, 1);

        for (size_t i = 0; i < pn.n; i++) {
            size_t ia = strmap_find(&valid_map, pn.a[i]);
            size_t ib = strmap_find(&valid_map, pn.b[i]);
            int32_t oa = (int32_t)ia, ob = (int32_t)ib;

            uint64_t k1 = ((uint64_t)(uint32_t)oa << 32) | (uint64_t)(uint32_t)ob;
            uint64_t k2 = ((uint64_t)(uint32_t)ob << 32) | (uint64_t)(uint32_t)oa;

            /* 逐个「不存在才追加」，自反对 (A,A) 只会进一次 */
            int n_pass = opt.no_reverse ? 1 : 2;
            for (int pass = 0; pass < n_pass; pass++) {
                uint64_t k = pass == 0 ? k1 : k2;
                int seen = 0;
                for (size_t j = 0; j < n_forced; j++)
                    if (forced_keys[j] == k) { seen = 1; break; }
                if (!seen) forced_keys[n_forced++] = k;
            }

            target_gene_mask[oa] = 1;
            target_gene_mask[ob] = 1;
        }

        for (size_t i = 0; i < n_forced; i++) {
            uint64_t key = forced_keys[i];
            uint64_t pid = (uint64_t)(uint32_t)(key >> 32) * (uint64_t)n_valid_genes
                         + (uint64_t)(uint32_t)(key & 0xFFFFFFFFULL);
            pairset_add(&target_pairs, pid);
        }

        have_target_pairs = 1;
        printf("Target gene pairs: %zu (from %s, %s)\n",
               n_forced, opt.pair_file,
               opt.no_reverse ? "direction as written, no reverse pairs"
                              : "reverse pairs added automatically");

        for (size_t i = 0; i < pn.n; i++) { free(pn.a[i]); free(pn.b[i]); }
        free(pn.a); free(pn.b);
        free(valid_map.names);
        free(valid_map.slot);
    }

    /* ---------- Tile ---------- */
    printf("Building spatial tiles...\n");
    TileSet ts;
    build_tiles(&ts, P.x, P.y, N, opt.tile_size);
    printf("Number of tiles: %zu\n", ts.n);

    /* ---------- 指纹 ---------- */
    uint64_t fp = 1469598103934665603ULL;
    fp = fnv1a_u64(fp, (uint64_t)opt.tile_size);
    fp = fnv1a_u64(fp, (uint64_t)(opt.max_radius * 1e9));
    fp = fnv1a_u64(fp, (uint64_t)(opt.radius_step * 1e9));
    fp = fnv1a_u64(fp, (uint64_t)n_radii);
    fp = fnv1a_u64(fp, (uint64_t)opt.permutation_mode);
    fp = fnv1a_u64(fp, (uint64_t)opt.min_observe_count);
    fp = fnv1a_u64(fp, opt.random_seed);
    fp = fnv1a_u64(fp, 0xC1C0DEULL);
    for (int k = 0; k < opt.n_select_cell; k++) fp = fnv1a_str(fp, opt.select_cell[k]);
    /* 目标基因对纳入指纹：换列表即视为参数变化，旧 checkpoint 作废 */
    fp = fnv1a_u64(fp, (uint64_t)n_forced);
    for (size_t i = 0; i < n_forced; i++) fp = fnv1a_u64(fp, forced_keys[i]);
    fp = fnv1a_u64(fp, (uint64_t)N);
    fp = fnv1a_update(fp, P.x, N * sizeof(float));
    fp = fnv1a_update(fp, P.y, N * sizeof(float));
    fp = fnv1a_update(fp, gene_ids, N * sizeof(int32_t));
    fp = fnv1a_update(fp, cell_types, N * sizeof(int32_t));
    for (size_t g = 0; g < n_valid_genes; g++) fp = fnv1a_str(fp, valid_genes[g]);
    for (size_t c = 0; c < cells.n; c++) fp = fnv1a_str(fp, cells.names[c]);

    /* ---------- 全局状态 + checkpoint ---------- */
    GlobalState G;
    global_init(&G, n_radii, radii);

    uint64_t n_done = 0;
    int have_state = 0;
    if (opt.resume) {
        if (load_checkpoint(ckpt_path, &G, fp, n_radii, &n_done)) {
            if (n_done > (uint64_t)opt.n_permutations) {
                fprintf(stderr,
                        "[checkpoint] 已完成 %" PRIu64 " 个 permutation，大于当前 --n-permutations %d；"
                        "请调大 --n-permutations 或加 --no-resume\n",
                        n_done, opt.n_permutations);
                return 1;
            }
            have_state = 1;
            if (n_done >= (uint64_t)opt.n_permutations)
                printf("[checkpoint] 命中：%" PRIu64 " 个 permutation 已全部完成，跳过计算，直接输出结果\n",
                       n_done);
            else
                printf("[checkpoint] 命中：已完成 %" PRIu64 "/%d 个 permutation，从第 %" PRIu64 " 个继续\n",
                       n_done, opt.n_permutations, n_done + 1);
        } else {
            FILE *probe = fopen(ckpt_path, "rb");
            if (probe) {
                fclose(probe);
                printf("[checkpoint] 数据或关键参数已变化，忽略旧 checkpoint，从头计算\n");
            }
        }
    } else {
        printf("[checkpoint] --no-resume：忽略已有 checkpoint，从头计算\n");
    }

    int n_threads = opt.n_workers;
    if ((size_t)n_threads > ts.n) n_threads = (int)ts.n;
    if (n_threads < 1) n_threads = 1;

    Worker *workers = (Worker *)xcalloc((size_t)n_threads, sizeof(Worker));
    for (int i = 0; i < n_threads; i++) {
        worker_init(&workers[i], n_valid_genes, n_radii);
        workers[i].target_gene_mask = target_gene_mask;
        workers[i].target_pairs = have_target_pairs ? &target_pairs : NULL;
        workers[i].n_valid_genes = n_valid_genes;
    }

    int32_t *shuffled = (int32_t *)xmalloc((N ? N : 1) * sizeof(int32_t));
    int32_t *scratch = (int32_t *)xmalloc((N ? N : 1) * sizeof(int32_t));

    /* ---------- 真实计数（单线程） ---------- */
    if (!have_state) {
        printf("\nCalculating real counts...\n");
        fflush(stdout);
        double t0 = now_seconds();
        for (size_t k = 0; k < ts.n; k++)
            process_tile(&G, &workers[0], &ts, &ts.tiles[k], gene_ids,
                         P.x, P.y, opt.tile_size, opt.max_radius, 1);
        printf("Observed gene pairs: %zu  (%.1fs)\n", G.n_pairs, now_seconds() - t0);
        if (G.n_pairs == 0 && !have_target_pairs) die("没有观察到任何 gene pair。");
        if (have_target_pairs) global_force_keys(&G, forced_keys, n_forced);
        save_checkpoint(ckpt_path, &G, fp, 0);
        printf("[checkpoint] 真实计数已保存：%s\n", ckpt_path);
    }

    /* ---------- 置换 ---------- */
    printf("\nPermutation mode: %s\n", opt.permutation_mode == MODE_GLOBAL ? "global" : "cell_type");
    printf("Running %d permutations...\n", opt.n_permutations);
    fflush(stdout);

    PermCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.G = &G;
    ctx.ts = &ts;
    ctx.x = P.x;
    ctx.y = P.y;
    ctx.tile_size = opt.tile_size;
    ctx.max_radius = opt.max_radius;
    mutex_init(&ctx.lock);
    for (int i = 0; i < n_threads; i++) workers[i].ctx = &ctx;

    for (int perm = (int)n_done; perm < opt.n_permutations; perm++) {
        double t0 = now_seconds();
        make_permutation(shuffled, gene_ids, N, &ct, opt.permutation_mode,
                         opt.random_seed + (uint64_t)perm, scratch);

        ctx.gene_ids = shuffled;
        ctx.next_tile = 0;

        thread_t *threads = (thread_t *)xmalloc((size_t)n_threads * sizeof(thread_t));
        for (int i = 1; i < n_threads; i++) thread_start(&threads[i], perm_worker, &workers[i]);
        perm_worker(&workers[0]);
        for (int i = 1; i < n_threads; i++) thread_join(threads[i]);
        free(threads);

        commit_permutation(&G);

        n_done = (uint64_t)perm + 1;

        if ((n_done % (uint64_t)opt.checkpoint_every) == 0 || g_stop ||
            n_done == (uint64_t)opt.n_permutations)
            save_checkpoint(ckpt_path, &G, fp, n_done);

        printf("Permutation %d/%d  (%.1fs)\n", perm + 1, opt.n_permutations, now_seconds() - t0);
        fflush(stdout);

        if (g_stop) {
            printf("\n[interrupt] 已在第 %" PRIu64 " 个 permutation 后保存 checkpoint：%s\n",
                   n_done, ckpt_path);
            printf("[interrupt] 重新运行同样的命令即可继续计算。\n");
            return 130;
        }
    }

    /* ---------- 输出 ---------- */
    printf("\nCalculating final statistics...\n");
    printf("Writing results...\n");
    fflush(stdout);

    mkdir_parent(opt.output_file);
    char *tmp_out = (char *)xmalloc(strlen(opt.output_file) + 16);
    sprintf(tmp_out, "%s.tmp", opt.output_file);
    FILE *out = fopen(tmp_out, "wb");
    if (!out) die("cannot open output file");

    fprintf(out, "observe_gene\treference_gene\tp_value\tmin_p_value\teffect_area\t"
                 "last_intersection\tmax_enrichment\tmax_z_score\t"
                 "max_enrichment_radius\tmax_z_radius\n");

    uint64_t n_perm = n_done;
    double eps = opt.eps;

    KeyRow *kr = (KeyRow *)xmalloc((G.n_pairs ? G.n_pairs : 1) * sizeof(KeyRow));
    for (size_t i = 0; i < G.n_pairs; i++) { kr[i].key = G.keys[i]; kr[i].row = i; }
    qsort(kr, G.n_pairs, sizeof(KeyRow), cmp_keyrow);

    double *real_c = (double *)xmalloc(n_radii * sizeof(double));
    double *mean = (double *)xmalloc(n_radii * sizeof(double));
    double *std = (double *)xmalloc(n_radii * sizeof(double));
    double *z = (double *)xmalloc(n_radii * sizeof(double));
    double *enr = (double *)xmalloc(n_radii * sizeof(double));
    double *p = (double *)xmalloc(n_radii * sizeof(double));

    char b1[64], b2[64], b3[64], b4[64], b5[64], b6[64], b7[64], b8[64];

    /* pair-file 模式输出全部请求的基因对（真实计数为 0 也保留）；
     * 否则沿用原行为：跳过真实计数全为 0 的基因对。 */
    int output_all = have_target_pairs;

    for (size_t k = 0; k < G.n_pairs; k++) {
        size_t row = kr[k].row;
        const int64_t *real_i = G.real_counts + row * n_radii;

        if (!output_all) {
            int any = 0;
            for (size_t b = 0; b < n_radii; b++) if (real_i[b] != 0) { any = 1; break; }
            if (!any) continue;
        }

        const double *ns = G.null_sum + row * n_radii;
        const double *nsq = G.null_sumsq + row * n_radii;
        const int32_t *ex = G.extreme + row * n_radii;

        for (size_t b = 0; b < n_radii; b++) {
            real_c[b] = (double)real_i[b];
            mean[b] = ns[b] / (double)n_perm;
            if (n_perm > 1) {
                double var = (nsq[b] - (ns[b] * ns[b] / (double)n_perm)) / (double)(n_perm - 1);
                if (var < 0) var = 0;
                std[b] = sqrt(var);
            } else {
                std[b] = 0.0;
            }
            z[b] = (real_c[b] - mean[b]) / (std[b] + eps);
            enr[b] = (real_c[b] + eps) / (mean[b] + eps);
            p[b] = ((double)ex[b] + 1.0) / ((double)n_perm + 1.0);
        }

        double effect_area = 0.0;
        {
            /* 与 np.trapezoid(max(real-null,0), radii) 逐位一致：
             * 先算 d*(y1+y0)/2.0，再用 numpy 的 pairwise sum 求和 */
            size_t nt = n_radii > 1 ? n_radii - 1 : 0;
            double *trap = (double *)xmalloc((nt ? nt : 1) * sizeof(double));
            for (size_t b = 0; b < nt; b++) {
                double d0 = real_c[b] - mean[b];
                double d1 = real_c[b + 1] - mean[b + 1];
                if (d0 < 0) d0 = 0;
                if (d1 < 0) d1 = 0;
                trap[b] = (radii[b + 1] - radii[b]) * (d0 + d1) / 2.0;
            }
            effect_area = nt ? numpy_sum(trap, nt) : 0.0;
            free(trap);
        }

        double last_intersection = 0.0;
        int has_intersection = 0;
        for (size_t b = 0; b + 1 < n_radii; b++) {
            double d1 = real_c[b] - mean[b];
            double d2 = real_c[b + 1] - mean[b + 1];
            if (d1 == 0) {
                last_intersection = radii[b];
                has_intersection = 1;
            } else if (d1 * d2 < 0) {
                double r1 = radii[b], r2 = radii[b + 1];
                last_intersection = r1 + (-d1) * (r2 - r1) / (d2 - d1);
                has_intersection = 1;
            }
        }

        size_t max_enr_idx = 0, max_z_idx = 0;
        for (size_t b = 1; b < n_radii; b++) {
            if (enr[b] > enr[max_enr_idx]) max_enr_idx = b;
            if (z[b] > z[max_z_idx]) max_z_idx = b;
        }
        double min_p = p[0];
        for (size_t b = 1; b < n_radii; b++) if (p[b] < min_p) min_p = p[b];

        uint64_t key = G.keys[row];
        int32_t obs = (int32_t)(key >> 32);
        int32_t ref = (int32_t)(key & 0xFFFFFFFFULL);

        format_double(b1, sizeof b1, p[max_z_idx]);
        format_double(b2, sizeof b2, min_p);
        format_double(b3, sizeof b3, effect_area);
        if (has_intersection) format_double(b4, sizeof b4, last_intersection);
        else snprintf(b4, sizeof b4, "None");
        format_double(b5, sizeof b5, enr[max_enr_idx]);
        format_double(b6, sizeof b6, z[max_z_idx]);
        format_double(b7, sizeof b7, radii[max_enr_idx]);
        format_double(b8, sizeof b8, radii[max_z_idx]);

        fprintf(out, "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
                valid_genes[obs], valid_genes[ref], b1, b2, b3, b4, b5, b6, b7, b8);
    }

    fflush(out);
    sync_file(out);
    fclose(out);
    if (replace_file(tmp_out, opt.output_file) != 0) die("cannot finalize output file");
    free(tmp_out);

    printf("\nFinished: %s\n", opt.output_file);
    if (opt.clear_checkpoint) {
        remove(ckpt_path);
        printf("Checkpoint removed.\n");
    } else {
        printf("Checkpoint kept: %s\n", ckpt_path);
    }

    free(real_c); free(mean); free(std); free(z); free(enr); free(p); free(kr);
    free(target_gene_mask);
    free(forced_keys);
    pairset_free(&target_pairs);
    free(ckpt_dir_owned);
    for (int i = 0; i < n_threads; i++) worker_free(&workers[i]);
    return 0;
}
