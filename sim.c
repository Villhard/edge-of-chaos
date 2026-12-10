#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_K 6
#define MAX_N 4096
#define GRID_DIM 10
#define GRID_CELLS (GRID_DIM * GRID_DIM)

typedef struct {
    float x, y;
    float vx, vy;
    int kind;
} Particle;

typedef struct {
    uint64_t s;
} Rng;

static inline uint64_t rng_next(Rng *r) {
    uint64_t x = r->s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    r->s = x;
    return x;
}

static inline float rng_f(Rng *r) {
    return (float)((rng_next(r) >> 11) * (1.0 / 9007199254740992.0));
}

static inline float rng_range(Rng *r, float a, float b) {
    return a + (b - a) * rng_f(r);
}

typedef struct {
    int n;
    int k;
    float r_max;
    float beta;
    float friction;
    float dt;
    float force_scale;
    float matrix[MAX_K][MAX_K];
    Particle p[MAX_N];
    int head[GRID_CELLS];
    int next[MAX_N];
} World;

static void world_init_particles(World *w, uint64_t seed) {
    Rng rng = {seed ? seed : 1};
    for (int i = 0; i < w->n; i++) {
        w->p[i].x = rng_f(&rng);
        w->p[i].y = rng_f(&rng);
        w->p[i].vx = 0.0f;
        w->p[i].vy = 0.0f;
        w->p[i].kind = i % w->k;
    }
}

static void generate_matrix(World *w, uint64_t seed, int family) {
    Rng rng = {seed * 2685821657736338717ULL + 1234567ULL};
    for (int i = 0; i < w->k; i++) {
        for (int j = 0; j < w->k; j++) {
            float v = rng_range(&rng, -1.0f, 1.0f);
            if (family == 1) {
                // Sparse strong interactions
                if (rng_f(&rng) < 0.42f) v = 0.0f;
                else v = (v > 0 ? 1.0f : -1.0f) * rng_range(&rng, 0.35f, 1.0f);
            } else if (family == 2) {
                // Cohesive species with asymmetric cross-species links
                if (i == j) v = rng_range(&rng, 0.25f, 0.95f);
                else if (rng_f(&rng) < 0.25f) v = 0.0f;
            } else if (family == 3) {
                // Chiral / predator-prey ring + noise
                if (i == j) v = rng_range(&rng, 0.3f, 0.85f);
                else if (j == (i + 1) % w->k) v = rng_range(&rng, 0.35f, 1.0f);
                else if (i == (j + 1) % w->k) v = rng_range(&rng, -0.95f, -0.25f);
                else v = rng_range(&rng, -0.55f, 0.55f);
            }
            w->matrix[i][j] = v;
        }
    }
}

static void world_step(World *w) {
    for (int c = 0; c < GRID_CELLS; c++) w->head[c] = -1;
    for (int i = 0; i < w->n; i++) {
        int gx = (int)(w->p[i].x * GRID_DIM);
        int gy = (int)(w->p[i].y * GRID_DIM);
        if (gx < 0) gx = 0; else if (gx >= GRID_DIM) gx = GRID_DIM - 1;
        if (gy < 0) gy = 0; else if (gy >= GRID_DIM) gy = GRID_DIM - 1;
        int cell = gy * GRID_DIM + gx;
        w->next[i] = w->head[cell];
        w->head[cell] = i;
    }

    float r_max = w->r_max;
    float r_max2 = r_max * r_max;
    float inv_r_max = 1.0f / r_max;
    float beta = w->beta;
    float inv_beta = 1.0f / beta;
    float inv_one_minus_beta = 1.0f / (1.0f - beta);

    for (int i = 0; i < w->n; i++) {
        float xi = w->p[i].x;
        float yi = w->p[i].y;
        int ki = w->p[i].kind;
        int gx = (int)(xi * GRID_DIM);
        int gy = (int)(yi * GRID_DIM);
        if (gx >= GRID_DIM) gx = GRID_DIM - 1;
        if (gy >= GRID_DIM) gy = GRID_DIM - 1;

        float fx = 0.0f, fy = 0.0f;

        for (int dy = -1; dy <= 1; dy++) {
            int ny = gy + dy;
            if (ny < 0) ny += GRID_DIM;
            else if (ny >= GRID_DIM) ny -= GRID_DIM;
            int row = ny * GRID_DIM;
            for (int dx = -1; dx <= 1; dx++) {
                int nx = gx + dx;
                if (nx < 0) nx += GRID_DIM;
                else if (nx >= GRID_DIM) nx -= GRID_DIM;
                int j = w->head[row + nx];
                while (j != -1) {
                    if (j != i) {
                        float rx = w->p[j].x - xi;
                        float ry = w->p[j].y - yi;
                        if (rx > 0.5f) rx -= 1.0f;
                        else if (rx < -0.5f) rx += 1.0f;
                        if (ry > 0.5f) ry -= 1.0f;
                        else if (ry < -0.5f) ry += 1.0f;

                        float d2 = rx * rx + ry * ry;
                        if (d2 > 1e-10f && d2 < r_max2) {
                            float dist = sqrtf(d2);
                            float q = dist * inv_r_max;
                            float f;
                            if (q < beta) {
                                f = q * inv_beta - 1.0f;
                            } else {
                                float a = w->matrix[ki][w->p[j].kind];
                                f = a * (1.0f - fabsf(2.0f * q - 1.0f - beta) * inv_one_minus_beta);
                            }
                            float inv_d = f / dist;
                            fx += rx * inv_d;
                            fy += ry * inv_d;
                        }
                    }
                    j = w->next[j];
                }
            }
        }

        w->p[i].vx = w->p[i].vx * w->friction + fx * w->force_scale * w->dt;
        w->p[i].vy = w->p[i].vy * w->friction + fy * w->force_scale * w->dt;
    }

    for (int i = 0; i < w->n; i++) {
        float x = w->p[i].x + w->p[i].vx * w->dt;
        float y = w->p[i].y + w->p[i].vy * w->dt;
        if (x < 0.0f) x += 1.0f; else if (x >= 1.0f) x -= 1.0f;
        if (y < 0.0f) y += 1.0f; else if (y >= 1.0f) y -= 1.0f;
        w->p[i].x = x;
        w->p[i].y = y;
    }
}

typedef struct {
    float speed_mean;
    float alignment;      // local velocity coherence (0..1)
    float density_cv;     // spatial clumping coefficient of variation
    float diversity;      // avg number of distinct species in neighborhood
    float empty_frac;     // fraction of empty 20x20 cells
    float score;
} Metrics;

static Metrics measure_world(World *w) {
    Metrics m = {0};
    const int B = 20;
    int counts[400] = {0};
    float speed_sum = 0.0f;

    for (int i = 0; i < w->n; i++) {
        int bx = (int)(w->p[i].x * B); if (bx >= B) bx = B - 1;
        int by = (int)(w->p[i].y * B); if (by >= B) by = B - 1;
        counts[by * B + bx]++;
        speed_sum += hypotf(w->p[i].vx, w->p[i].vy);
    }
    m.speed_mean = speed_sum / w->n;

    float mean_c = (float)w->n / 400.0f;
    float var_c = 0.0f;
    int empty = 0;
    for (int i = 0; i < 400; i++) {
        float d = counts[i] - mean_c;
        var_c += d * d;
        if (counts[i] == 0) empty++;
    }
    m.density_cv = sqrtf(var_c / 400.0f) / (mean_c + 1e-6f);
    m.empty_frac = (float)empty / 400.0f;

    // Local alignment & species diversity inside r = 0.06
    float align_sum = 0.0f;
    int align_cnt = 0;
    float div_sum = 0.0f;
    float r_chk2 = 0.06f * 0.06f;

    for (int i = 0; i < w->n; i += 2) {
        float xi = w->p[i].x, yi = w->p[i].y;
        float vxi = w->p[i].vx, vyi = w->p[i].vy;
        float vi = hypotf(vxi, vyi);
        int mask = 1 << w->p[i].kind;
        float dot_acc = 0.0f;
        int n_nb = 0;

        for (int j = 0; j < w->n; j++) {
            if (j == i) continue;
            float rx = w->p[j].x - xi;
            float ry = w->p[j].y - yi;
            if (rx > 0.5f) rx -= 1.0f; else if (rx < -0.5f) rx += 1.0f;
            if (ry > 0.5f) ry -= 1.0f; else if (ry < -0.5f) ry += 1.0f;
            if (rx * rx + ry * ry < r_chk2) {
                mask |= (1 << w->p[j].kind);
                float vj = hypotf(w->p[j].vx, w->p[j].vy);
                if (vi > 0.02f && vj > 0.02f) {
                    dot_acc += (vxi * w->p[j].vx + vyi * w->p[j].vy) / (vi * vj);
                    n_nb++;
                }
            }
        }
        int bits = __builtin_popcount(mask);
        div_sum += (float)bits;
        if (n_nb >= 3) {
            align_sum += dot_acc / n_nb;
            align_cnt++;
        }
    }
    m.diversity = div_sum / (w->n / 2.0f);
    m.alignment = align_cnt > 20 ? (align_sum / align_cnt) : 0.0f;

    // "Edge of chaos" score:
    // Want moderate speed (not frozen, not boiling), clear clumping (density_cv 1.0..3.0),
    // positive local alignment (gliders/worms/vortices), multi-species symbiosis (diversity > 2.2),
    // and open space (empty_frac 0.25..0.85) so organisms have room to move.
    float s_speed = expf(-powf((m.speed_mean - 0.16f) / 0.11f, 2.0f));
    float s_clump = expf(-powf((m.density_cv - 1.8f) / 1.0f, 2.0f));
    float s_empty = (m.empty_frac > 0.15f && m.empty_frac < 0.88f) ? 1.0f : 0.2f;
    float s_align = fmaxf(0.0f, m.alignment);
    float s_div = fminf(1.0f, fmaxf(0.0f, (m.diversity - 1.4f) / 2.5f));

    m.score = s_speed * s_clump * s_empty * (0.35f + 1.4f * s_align) * (0.4f + 0.6f * s_div);
    return m;
}

// Bioluminescent palette for 6 species (RGB 0..1)
static const float PALETTE[6][3] = {
    {0.98f, 0.32f, 0.42f}, // coral crimson
    {0.22f, 0.88f, 0.78f}, // electric cyan
    {0.98f, 0.78f, 0.24f}, // amber gold
    {0.58f, 0.44f, 0.98f}, // ultraviolet
    {0.36f, 0.94f, 0.46f}, // biolum green
    {0.96f, 0.56f, 0.88f}, // orchid pink
};

static void render_specimen(World *w, const char *ppm_path, int size, int warmup, int trail_steps) {
    float *buf = (float *)calloc((size_t)size * size * 3, sizeof(float));
    if (!buf) return;

    // Deep abyssal background
    for (int i = 0; i < size * size; i++) {
        buf[i * 3 + 0] = 0.025f;
        buf[i * 3 + 1] = 0.032f;
        buf[i * 3 + 2] = 0.052f;
    }

    for (int t = 0; t < warmup; t++) world_step(w);

    for (int t = 0; t < trail_steps; t++) {
        world_step(w);
        // Gentle decay to create glowing trails
        float decay = (t < trail_steps - 1) ? 0.945f : 1.0f;
        for (int i = 0; i < size * size; i++) {
            buf[i * 3 + 0] = 0.025f + (buf[i * 3 + 0] - 0.025f) * decay;
            buf[i * 3 + 1] = 0.032f + (buf[i * 3 + 1] - 0.032f) * decay;
            buf[i * 3 + 2] = 0.052f + (buf[i * 3 + 2] - 0.052f) * decay;
        }

        int is_final = (t == trail_steps - 1);
        float intensity = is_final ? 1.15f : 0.22f;
        int rad = is_final ? 3 : 2;

        for (int i = 0; i < w->n; i++) {
            float px = w->p[i].x * size;
            float py = w->p[i].y * size;
            int cx = (int)px;
            int cy = (int)py;
            int k = w->p[i].kind % 6;
            float cr = PALETTE[k][0], cg = PALETTE[k][1], cb = PALETTE[k][2];

            for (int dy = -rad; dy <= rad; dy++) {
                int y = (cy + dy + size) % size;
                for (int dx = -rad; dx <= rad; dx++) {
                    int x = (cx + dx + size) % size;
                    float d2 = (float)(dx * dx + dy * dy);
                    float wgt = expf(-d2 / (is_final ? 2.6f : 1.6f)) * intensity;
                    int idx = (y * size + x) * 3;
                    buf[idx + 0] += cr * wgt;
                    buf[idx + 1] += cg * wgt;
                    buf[idx + 2] += cb * wgt;
                }
            }
        }
    }

    FILE *f = fopen(ppm_path, "wb");
    if (f) {
        fprintf(f, "P6\n%d %d\n255\n", size, size);
        unsigned char *row = (unsigned char *)malloc((size_t)size * 3);
        for (int y = 0; y < size; y++) {
            for (int x = 0; x < size; x++) {
                int idx = (y * size + x) * 3;
                // Soft filmic tone mapping
                for (int c = 0; c < 3; c++) {
                    float v = buf[idx + c];
                    v = v / (1.0f + v * 0.45f);
                    if (v < 0.0f) v = 0.0f;
                    if (v > 1.0f) v = 1.0f;
                    row[x * 3 + c] = (unsigned char)(powf(v, 0.88f) * 255.0f);
                }
            }
            fwrite(row, 1, (size_t)size * 3, f);
        }
        free(row);
        fclose(f);
    }
    free(buf);
}

static void print_matrix_json(World *w) {
    printf("[");
    for (int i = 0; i < w->k; i++) {
        printf("[");
        for (int j = 0; j < w->k; j++) {
            printf("%.3f%s", w->matrix[i][j], j + 1 < w->k ? "," : "");
        }
        printf("]%s", i + 1 < w->k ? "," : "");
    }
    printf("]");
}

int main(int argc, char **argv) {
    World w;
    memset(&w, 0, sizeof(w));
    w.n = 1200;
    w.k = 6;
    w.r_max = 0.10f;
    w.beta = 0.30f;
    w.friction = 0.84f;
    w.dt = 0.02f;
    w.force_scale = 0.85f;

    if (argc >= 2 && strcmp(argv[1], "explore") == 0) {
        int count = argc >= 3 ? atoi(argv[2]) : 160;
        w.n = 800;
        for (int s = 1; s <= count; s++) {
            int family = (s - 1) % 4;
            generate_matrix(&w, (uint64_t)s, family);
            world_init_particles(&w, (uint64_t)(s * 97 + 13));
            for (int t = 0; t < 320; t++) world_step(&w);
            Metrics m = measure_world(&w);
            printf("seed=%d family=%d score=%.4f speed=%.3f align=%.3f cv=%.2f div=%.2f empty=%.2f\n",
                   s, family, m.score, m.speed_mean, m.alignment, m.density_cv, m.diversity, m.empty_frac);
        }
        return 0;
    }

    if (argc >= 5 && strcmp(argv[1], "render") == 0) {
        int seed = atoi(argv[2]);
        int family = atoi(argv[3]);
        const char *out = argv[4];
        w.n = 1600;
        generate_matrix(&w, (uint64_t)seed, family);
        world_init_particles(&w, (uint64_t)(seed * 97 + 13));
        render_specimen(&w, out, 900, 520, 65);
        printf("{\"seed\":%d,\"family\":%d,\"matrix\":", seed, family);
        print_matrix_json(&w);
        printf("}\n");
        return 0;
    }

    fprintf(stderr, "Usage:\n  %s explore [count]\n  %s render <seed> <family> <out.ppm>\n", argv[0], argv[0]);
    return 1;
}
