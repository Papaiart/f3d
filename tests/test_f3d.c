/*
 * F3D tests: resting contacts, stacking, rolling and sliding against analytic results, restitution, momentum,
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 * meshes, tunnelling, ray casts, sleeping, kinematic bodies and determinism.
 */
#include "f3d.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures, checks;

#define CHECK(cond, ...)                                                                                           \
    do {                                                                                                           \
        checks++;                                                                                                  \
        if (!(cond)) {                                                                                             \
            failures++;                                                                                            \
            printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                          \
            printf(__VA_ARGS__);                                                                                   \
            printf("\n");                                                                                          \
        }                                                                                                          \
    } while (0)

#define DT (1.0f / 60.0f)
#define DEG (3.14159265f / 180.0f)

static f3_world *new_world(void)
{
    f3_world_def wd = f3_world_def_default();
    return f3_world_create(&wd);
}

static f3_body *add(f3_world *w, f3_body_type type, f3_shape shape, f3_vec3 p, f3_quat q)
{
    f3_body_def bd = f3_body_def_default();
    bd.type = type;
    bd.shape = shape;
    bd.position = p;
    bd.orientation = q;
    return f3_world_create_body(w, &bd);
}

/* a static box whose top is at y = 0 */
static f3_body *ground(f3_world *w)
{
    return add(w, F3_STATIC, f3_box(f3_v3(50.0f, 0.5f, 50.0f)), f3_v3(0.0f, -0.5f, 0.0f), f3_q_identity());
}

static void run(f3_world *w, float seconds)
{
    int steps = (int)(seconds / DT + 0.5f);
    for (int i = 0; i < steps; i++) f3_world_step(w, DT);
}

static f3_vec3 axis_y(const f3_body *b) { return f3_rotate(b->orientation, f3_v3(0.0f, 1.0f, 0.0f)); }

static int finite3(f3_vec3 v) { return v.x == v.x && v.y == v.y && v.z == v.z && fabsf(v.x) < 1e6f && fabsf(v.y) < 1e6f && fabsf(v.z) < 1e6f; }

/* A grid mesh on the XZ plane, cells x cells, size wide, rotated by a slope about Z (positive: rises towards -x).
   Returns its triangles' normal direction as up. */
static f3_mesh *plane_mesh(int cells, float size, float slope_radians)
{
    int n = cells + 1;
    float *pos = (float *)malloc(sizeof(float) * 3 * (size_t)(n * n));
    uint32_t *idx = (uint32_t *)malloc(sizeof(uint32_t) * 6 * (size_t)(cells * cells));
    float c = cosf(slope_radians), s = sinf(slope_radians);
    for (int z = 0; z < n; z++)
        for (int x = 0; x < n; x++) {
            float px = ((float)x / cells - 0.5f) * size, pz = ((float)z / cells - 0.5f) * size;
            float *p = &pos[(z * n + x) * 3];
            p[0] = px * c;
            p[1] = -px * s;
            p[2] = pz;
        }
    int k = 0;
    for (int z = 0; z < cells; z++)
        for (int x = 0; x < cells; x++) {
            uint32_t i0 = (uint32_t)(z * n + x), i1 = i0 + 1, i2 = i0 + (uint32_t)n, i3 = i2 + 1;
            /* counter-clockwise seen from above */
            idx[k++] = i0; idx[k++] = i2; idx[k++] = i1;
            idx[k++] = i1; idx[k++] = i2; idx[k++] = i3;
        }
    f3_mesh *m = f3_mesh_create(pos, 0, n * n, idx, 4, cells * cells * 2);
    free(pos);
    free(idx);
    return m;
}

static float terrain_height(float x, float z) { return 0.6f * sinf(x * 0.5f) * cosf(z * 0.4f) + 0.3f * sinf(x * 1.3f + z * 0.9f); }

static f3_mesh *terrain_mesh(int cells, float size)
{
    int n = cells + 1;
    float *pos = (float *)malloc(sizeof(float) * 3 * (size_t)(n * n));
    uint16_t *idx = (uint16_t *)malloc(sizeof(uint16_t) * 6 * (size_t)(cells * cells));
    for (int z = 0; z < n; z++)
        for (int x = 0; x < n; x++) {
            float px = ((float)x / cells - 0.5f) * size, pz = ((float)z / cells - 0.5f) * size;
            float *p = &pos[(z * n + x) * 3];
            p[0] = px;
            p[1] = terrain_height(px, pz);
            p[2] = pz;
        }
    int k = 0;
    for (int z = 0; z < cells; z++)
        for (int x = 0; x < cells; x++) {
            uint16_t i0 = (uint16_t)(z * n + x), i1 = (uint16_t)(i0 + 1), i2 = (uint16_t)(i0 + n), i3 = (uint16_t)(i2 + 1);
            idx[k++] = i0; idx[k++] = i2; idx[k++] = i1;
            idx[k++] = i1; idx[k++] = i2; idx[k++] = i3;
        }
    f3_mesh *m = f3_mesh_create(pos, 0, n * n, idx, 2, cells * cells * 2);
    free(pos);
    free(idx);
    return m;
}

static uint32_t rng = 12345u;
static float frand(float lo, float hi)
{
    rng = rng * 1664525u + 1013904223u;
    return lo + (hi - lo) * (float)(rng >> 8) / 16777216.0f;
}

/* ------------------------------------------------------------------------------------------------------------ */

static void test_sphere_rests(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *s = add(w, F3_DYNAMIC, f3_sphere(0.5f), f3_v3(0.0f, 3.0f, 0.0f), f3_q_identity());
    run(w, 3.0f);
    CHECK(fabsf(s->position.y - 0.5f) < 0.02f, "sphere height %.4f, expected 0.5", s->position.y);
    run(w, 2.0f);
    CHECK(!s->awake, "sphere should be asleep");
    f3_world_destroy(w);
}

static void test_box_rests_flat(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.3f, 0.4f)), f3_v3(0.2f, 2.0f, -0.3f), f3_q_identity());
    run(w, 3.0f);
    CHECK(fabsf(b->position.y - 0.3f) < 0.02f, "box height %.4f, expected 0.3", b->position.y);
    CHECK(fabsf(b->position.x - 0.2f) < 0.01f && fabsf(b->position.z + 0.3f) < 0.01f, "box drifted to %.3f %.3f",
          b->position.x, b->position.z);
    CHECK(axis_y(b).y > 0.9999f, "box tilted: up.y %.5f", axis_y(b).y);
    run(w, 2.0f);
    CHECK(!b->awake, "box should be asleep");
    f3_world_destroy(w);
}

static void test_box_stack(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *boxes[8];
    for (int i = 0; i < 8; i++)
        boxes[i] = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(0.0f, 0.5f + 1.01f * (float)i, 0.0f), f3_q_identity());
    run(w, 8.0f);
    f3_body *top = boxes[7];
    CHECK(fabsf(top->position.x) < 0.05f && fabsf(top->position.z) < 0.05f, "stack top drifted to %.3f %.3f",
          top->position.x, top->position.z);
    CHECK(fabsf(top->position.y - 7.5f) < 0.06f, "stack top at %.3f, expected 7.5", top->position.y);
    int asleep = 0;
    for (int i = 0; i < 8; i++) asleep += !boxes[i]->awake;
    CHECK(asleep == 8, "%d of 8 stacked boxes asleep", asleep);

    /* a push on the bottom box wakes the whole stack */
    f3_body_apply_impulse(boxes[0], f3_v3(200.0f, 0.0f, 0.0f), boxes[0]->position);
    f3_world_step(w, DT);
    f3_world_step(w, DT);
    int awake = 0;
    for (int i = 0; i < 8; i++) awake += boxes[i]->awake;
    CHECK(awake >= 2, "only %d boxes woke after the push", awake);
    f3_world_destroy(w);
}

static void test_capsule_lying(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *c = add(w, F3_DYNAMIC, f3_capsule(0.3f, 0.5f), f3_v3(0.0f, 1.0f, 0.0f), f3_q_axis_angle(f3_v3(0, 0, 1), 90.0f * DEG));
    run(w, 3.0f);
    CHECK(fabsf(c->position.y - 0.3f) < 0.02f, "capsule height %.4f, expected 0.3", c->position.y);
    CHECK(fabsf(axis_y(c).y) < 0.02f, "capsule axis tilted: %.4f", axis_y(c).y);
    CHECK(fabsf(c->position.x) < 0.02f, "capsule rolled to x %.3f", c->position.x);
    f3_world_destroy(w);
}

static void test_capsule_falls_over(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *c = add(w, F3_DYNAMIC, f3_capsule(0.25f, 0.6f), f3_v3(0.0f, 0.9f, 0.0f), f3_q_axis_angle(f3_v3(1, 0, 0), 8.0f * DEG));
    run(w, 5.0f);
    CHECK(fabsf(axis_y(c).y) < 0.05f, "capsule should lie down, axis.y %.3f", axis_y(c).y);
    CHECK(fabsf(c->position.y - 0.25f) < 0.03f, "capsule height %.3f, expected 0.25", c->position.y);
    f3_world_destroy(w);
}

static void test_box_settles_flat(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_quat q = f3_q_mul(f3_q_axis_angle(f3_v3(0, 0, 1), 35.0f * DEG), f3_q_axis_angle(f3_v3(1, 0, 0), 25.0f * DEG));
    f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.4f, 0.4f, 0.4f)), f3_v3(0.0f, 2.0f, 0.0f), q);
    run(w, 5.0f);
    f3_mat3 r = f3_q_to_mat3(b->orientation);
    float up = f3_maxf(fabsf(r.c0.y), f3_maxf(fabsf(r.c1.y), fabsf(r.c2.y)));
    CHECK(up > 0.999f, "box did not land on a face: best axis.y %.4f", up);
    CHECK(fabsf(b->position.y - 0.4f) < 0.02f, "box height %.4f, expected 0.4", b->position.y);
    f3_world_destroy(w);
}

static void test_sphere_rolls_down_ramp(void)
{
    const float slope = 20.0f * DEG;
    f3_mesh *mesh = plane_mesh(16, 30.0f, slope);
    f3_world *w = new_world();
    f3_body_def bd = f3_body_def_default();
    bd.type = F3_STATIC;
    bd.shape = f3_mesh_shape(mesh);
    f3_world_create_body(w, &bd);
    /* resting on the slope: centre one radius along the normal */
    f3_vec3 n = f3_v3(sinf(slope), cosf(slope), 0.0f);
    f3_body *s = add(w, F3_DYNAMIC, f3_sphere(0.5f), f3_scale(n, 0.5f), f3_q_identity());
    s->linear_damping = s->angular_damping = 0.0f;
    f3_vec3 start = s->position;
    run(w, 1.0f);
    float travelled = f3_len(f3_sub(s->position, start));
    float expected = 0.5f * (5.0f / 7.0f) * 9.81f * sinf(slope) * 1.0f;
    CHECK(fabsf(travelled - expected) < 0.08f * expected, "rolled %.3f m in 1 s, expected %.3f (5/7 g sin)", travelled, expected);
    float height = f3_dot(f3_sub(s->position, f3_v3_zero()), n);
    CHECK(fabsf(height - 0.5f) < 0.03f, "sphere left the ramp surface: %.3f", height);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

static void test_box_friction_on_ramp(void)
{
    const float slope = 30.0f * DEG;
    f3_mesh *mesh = plane_mesh(8, 30.0f, slope);
    f3_vec3 n = f3_v3(sinf(slope), cosf(slope), 0.0f);
    f3_quat tilt = f3_q_axis_angle(f3_v3(0, 0, 1), -slope); /* the box's up becomes the ramp's normal */
    for (int sliding = 0; sliding < 2; sliding++) {
        float mu = sliding ? 0.2f : 0.8f;
        f3_world *w = new_world();
        f3_body_def bd = f3_body_def_default();
        bd.type = F3_STATIC;
        bd.shape = f3_mesh_shape(mesh);
        bd.friction = mu;
        f3_world_create_body(w, &bd);
        f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.4f, 0.25f, 0.4f)), f3_scale(n, 0.25f), tilt);
        b->friction = mu;
        b->linear_damping = b->angular_damping = 0.0f;
        f3_vec3 start = b->position;
        run(w, 1.0f);
        float travelled = f3_len(f3_sub(b->position, start));
        if (!sliding) {
            CHECK(travelled < 0.03f, "box with mu 0.8 on a 30 degree slope moved %.3f m", travelled);
        } else {
            float expected = 0.5f * 9.81f * (sinf(slope) - mu * cosf(slope));
            CHECK(fabsf(travelled - expected) < 0.08f * expected, "box slid %.3f m in 1 s, expected %.3f", travelled, expected);
            CHECK(axis_y(b).x > 0.45f, "sliding box tipped over: up %.3f %.3f", axis_y(b).x, axis_y(b).y);
        }
        f3_world_destroy(w);
    }
    f3_mesh_destroy(mesh);
}

static void test_restitution(void)
{
    for (int bouncy = 0; bouncy < 2; bouncy++) {
        f3_world *w = new_world();
        f3_body *g = ground(w);
        f3_body *s = add(w, F3_DYNAMIC, f3_sphere(0.25f), f3_v3(0.0f, 2.25f, 0.0f), f3_q_identity());
        s->restitution = g->restitution = bouncy ? 0.8f : 0.0f;
        s->linear_damping = 0.0f;
        int hit = 0;
        float peak = 0.0f;
        for (int i = 0; i < 240; i++) {
            float vy = s->linear_velocity.y;
            f3_world_step(w, DT);
            if (!hit && vy < 0.0f && s->linear_velocity.y > 0.0f) hit = 1;
            if (hit && s->position.y - 0.25f > peak) peak = s->position.y - 0.25f;
            if (hit && s->linear_velocity.y < 0.0f && peak > 0.0f) break;
        }
        if (bouncy) {
            float expected = 0.8f * 0.8f * 2.0f;
            CHECK(hit && fabsf(peak - expected) < 0.12f * expected, "bounced to %.3f m, expected %.3f", peak, expected);
        } else {
            CHECK(peak < 0.02f, "inelastic ball bounced to %.3f m", peak);
        }
        f3_world_destroy(w);
    }
}

static void test_momentum(void)
{
    f3_world_def wd = f3_world_def_default();
    wd.gravity = f3_v3_zero();
    f3_world *w = f3_world_create(&wd);
    f3_body *a = add(w, F3_DYNAMIC, f3_sphere(0.5f), f3_v3(-2.0f, 0.0f, 0.0f), f3_q_identity());
    f3_body *b = add(w, F3_DYNAMIC, f3_sphere(0.5f), f3_v3(2.0f, 0.0f, 0.0f), f3_q_identity());
    a->restitution = b->restitution = 1.0f;
    a->linear_damping = b->linear_damping = 0.0f;
    f3_body_set_velocity(a, f3_v3(3.0f, 0.0f, 0.0f), f3_v3_zero());
    f3_body_set_velocity(b, f3_v3(-1.0f, 0.0f, 0.0f), f3_v3_zero());
    run(w, 2.0f);
    CHECK(fabsf(a->linear_velocity.x + 1.0f) < 0.05f && fabsf(b->linear_velocity.x - 3.0f) < 0.05f,
          "elastic collision of equal masses should swap velocities: %.3f %.3f", a->linear_velocity.x, b->linear_velocity.x);
    float p = a->mass * a->linear_velocity.x + b->mass * b->linear_velocity.x, p0 = a->mass * 2.0f;
    CHECK(fabsf(p - p0) < 1e-3f * fabsf(p0), "momentum %.3f, expected %.3f", p, p0);
    f3_world_destroy(w);
}

static void test_capsule_pairs(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_quat lying_x = f3_q_axis_angle(f3_v3(0, 0, 1), 90.0f * DEG), lying_z = f3_q_axis_angle(f3_v3(1, 0, 0), 90.0f * DEG);
    /* a capsule across another, and one on a box */
    f3_body *lower = add(w, F3_DYNAMIC, f3_capsule(0.2f, 0.8f), f3_v3(0.0f, 0.2f, 0.0f), lying_x);
    f3_body *upper = add(w, F3_DYNAMIC, f3_capsule(0.2f, 0.8f), f3_v3(0.0f, 0.65f, 0.0f), lying_z);
    f3_body *box = add(w, F3_STATIC, f3_box(f3_v3(1.0f, 0.5f, 1.0f)), f3_v3(5.0f, 0.5f, 0.0f), f3_q_identity());
    f3_body *on_box = add(w, F3_DYNAMIC, f3_capsule(0.2f, 0.5f), f3_v3(5.0f, 1.4f, 0.0f), lying_x);
    /* two side by side, the upper one resting in the groove... a single pair parallel: on top */
    f3_body *p1 = add(w, F3_DYNAMIC, f3_capsule(0.2f, 0.6f), f3_v3(-5.0f, 0.2f, 0.0f), lying_x);
    f3_body *p2 = add(w, F3_DYNAMIC, f3_capsule(0.2f, 0.6f), f3_v3(-5.0f, 0.62f, 0.0f), lying_x);
    (void)box;
    run(w, 3.0f);
    CHECK(fabsf(upper->position.y - 0.6f) < 0.03f, "crossed capsule at %.3f, expected 0.6", upper->position.y);
    CHECK(fabsf(lower->position.y - 0.2f) < 0.02f, "lower capsule at %.3f, expected 0.2", lower->position.y);
    CHECK(fabsf(on_box->position.y - 1.2f) < 0.02f, "capsule on the box at %.3f, expected 1.2", on_box->position.y);
    CHECK(fabsf(axis_y(on_box).y) < 0.02f, "capsule on the box tilted %.3f", axis_y(on_box).y);
    /* a capsule balanced on a parallel one rolls off to one side or the other, but never sinks into it */
    float gap = f3_len(f3_sub(p2->position, p1->position));
    CHECK(gap > 0.38f, "parallel capsules overlap: centres %.3f apart", gap);
    f3_world_destroy(w);
}

/* resting across the seams of a triangle grid: no bumps from the inner edges */
static void test_resting_on_mesh(void)
{
    f3_mesh *mesh = plane_mesh(20, 20.0f, 0.0f);
    f3_world *w = new_world();
    f3_body_def bd = f3_body_def_default();
    bd.type = F3_STATIC;
    bd.shape = f3_mesh_shape(mesh);
    f3_world_create_body(w, &bd);
    /* cells are 1 m: put everything over the edges and corners */
    f3_body *s = add(w, F3_DYNAMIC, f3_sphere(0.3f), f3_v3(1.0f, 1.0f, 1.0f), f3_q_identity());
    f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.7f, 0.2f, 0.45f)), f3_v3(-2.0f, 1.0f, 0.0f), f3_q_axis_angle(f3_v3(0, 1, 0), 0.3f));
    f3_body *c = add(w, F3_DYNAMIC, f3_capsule(0.2f, 0.6f), f3_v3(3.0f, 1.0f, -2.0f),
                     f3_q_mul(f3_q_axis_angle(f3_v3(0, 1, 0), 0.7f), f3_q_axis_angle(f3_v3(0, 0, 1), 90.0f * DEG)));
    run(w, 3.0f);
    CHECK(fabsf(s->position.y - 0.3f) < 0.02f, "sphere on the mesh at %.4f, expected 0.3", s->position.y);
    CHECK(fabsf(b->position.y - 0.2f) < 0.02f && axis_y(b).y > 0.9999f, "box on the mesh at %.4f, up.y %.5f", b->position.y,
          axis_y(b).y);
    CHECK(fabsf(c->position.y - 0.2f) < 0.02f && fabsf(axis_y(c).y) < 0.02f, "capsule on the mesh at %.4f, axis.y %.4f",
          c->position.y, axis_y(c).y);
    CHECK(fabsf(b->position.x + 2.0f) < 0.01f && fabsf(b->position.z) < 0.01f, "box crept to %.3f %.3f", b->position.x, b->position.z);
    run(w, 2.0f);
    CHECK(!s->awake && !b->awake && !c->awake, "bodies on the mesh should sleep (%d %d %d awake)", s->awake, b->awake, c->awake);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

static void test_rolling_resistance(void)
{
    float travelled[2];
    for (int k = 0; k < 2; k++) {
        f3_world *w = new_world();
        ground(w);
        f3_body *s = add(w, F3_DYNAMIC, f3_sphere(0.5f), f3_v3(0.0f, 0.5f, 0.0f), f3_q_identity());
        s->linear_damping = s->angular_damping = 0.0f;
        s->rolling_resistance = k ? 0.1f : 0.0f;
        /* rolling without slipping at 3 m/s */
        f3_body_set_velocity(s, f3_v3(3.0f, 0.0f, 0.0f), f3_v3(0.0f, 0.0f, -6.0f));
        run(w, 4.0f);
        travelled[k] = s->position.x;
    }
    CHECK(fabsf(travelled[0] - 12.0f) < 0.3f, "a free ball should roll on at 3 m/s: %.3f m in 4 s", travelled[0]);
    /* resistance torque 0.1 * r * m g against rolling: deceleration 5/7 * 0.1 g, stops after v / a */
    float a = 5.0f / 7.0f * 0.1f * 9.81f, expected = 3.0f * 3.0f / (2.0f * a);
    CHECK(fabsf(travelled[1] - expected) < 0.1f * expected, "ball with rolling resistance stopped after %.3f m, expected %.3f",
          travelled[1], expected);
}

static void test_mixed_on_terrain(void)
{
    f3_mesh *mesh = terrain_mesh(40, 40.0f);
    f3_world *w = new_world();
    f3_body_def bd = f3_body_def_default();
    bd.type = F3_STATIC;
    bd.shape = f3_mesh_shape(mesh);
    f3_world_create_body(w, &bd);
    f3_body *bodies[60];
    for (int i = 0; i < 60; i++) {
        f3_shape shape = i % 3 == 0 ? f3_sphere(frand(0.2f, 0.5f))
                         : i % 3 == 1 ? f3_box(f3_v3(frand(0.2f, 0.5f), frand(0.2f, 0.5f), frand(0.2f, 0.5f)))
                                      : f3_capsule(frand(0.15f, 0.35f), frand(0.2f, 0.5f));
        f3_quat q = f3_q_axis_angle(f3_v3(frand(-1, 1), frand(-1, 1), frand(-1, 1)), frand(0.0f, 3.0f));
        bodies[i] = add(w, F3_DYNAMIC, shape, f3_v3(frand(-8, 8), frand(3, 10), frand(-8, 8)), q);
        bodies[i]->rolling_resistance = 0.1f; /* or the balls roll to and fro in the valleys for a long time */
    }
    run(w, 8.0f);
    int below = 0, broken = 0, asleep = 0;
    for (int i = 0; i < 60; i++) {
        f3_body *b = bodies[i];
        if (!finite3(b->position) || !finite3(b->linear_velocity)) broken++;
        if (b->position.y < terrain_height(b->position.x, b->position.z) - 0.05f) below++;
        asleep += !b->awake;
    }
    CHECK(broken == 0, "%d bodies have NaN or exploding state", broken);
    CHECK(below == 0, "%d bodies fell through the terrain", below);
    CHECK(asleep >= 50, "only %d of 60 bodies on the terrain are asleep after 8 s", asleep);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

static void test_no_tunnelling(void)
{
    f3_world *w = new_world();
    add(w, F3_STATIC, f3_box(f3_v3(5.0f, 0.05f, 5.0f)), f3_v3(0.0f, 0.0f, 0.0f), f3_q_identity());
    f3_mesh *mesh = plane_mesh(4, 10.0f, 0.0f);
    f3_body_def bd = f3_body_def_default();
    bd.type = F3_STATIC;
    bd.shape = f3_mesh_shape(mesh);
    bd.position = f3_v3(20.0f, 0.0f, 0.0f);
    f3_world_create_body(w, &bd);
    f3_body *s = add(w, F3_DYNAMIC, f3_sphere(0.1f), f3_v3(0.0f, 5.0f, 0.0f), f3_q_identity());
    f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.1f, 0.1f, 0.1f)), f3_v3(20.0f, 5.0f, 0.0f), f3_q_identity());
    f3_body *c = add(w, F3_DYNAMIC, f3_capsule(0.08f, 0.1f), f3_v3(21.0f, 5.0f, 0.0f), f3_q_identity());
    f3_body_set_velocity(s, f3_v3(0.0f, -150.0f, 0.0f), f3_v3_zero());
    f3_body_set_velocity(b, f3_v3(0.0f, -150.0f, 0.0f), f3_v3(0.0f, 0.0f, 0.0f));
    f3_body_set_velocity(c, f3_v3(0.0f, -150.0f, 0.0f), f3_v3_zero());
    run(w, 1.0f);
    CHECK(s->position.y > 0.0f, "fast sphere went through the thin box: y %.3f", s->position.y);
    CHECK(b->position.y > 0.0f, "fast box went through the mesh: y %.3f", b->position.y);
    CHECK(c->position.y > 0.0f, "fast capsule went through the mesh: y %.3f", c->position.y);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

static void test_raycast(void)
{
    f3_mesh *mesh = plane_mesh(4, 10.0f, 0.0f);
    f3_world *w = new_world();
    f3_body_def bd = f3_body_def_default();
    bd.type = F3_STATIC;
    bd.shape = f3_mesh_shape(mesh);
    f3_world_create_body(w, &bd);
    f3_body *sphere = add(w, F3_STATIC, f3_sphere(0.5f), f3_v3(0.0f, 1.0f, 0.0f), f3_q_identity());
    f3_body *box = add(w, F3_STATIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(3.0f, 1.0f, 0.0f), f3_q_axis_angle(f3_v3(0, 1, 0), 45.0f * DEG));
    f3_body *capsule = add(w, F3_STATIC, f3_capsule(0.3f, 0.5f), f3_v3(-3.0f, 1.0f, 0.0f), f3_q_identity());
    f3_raycast_hit hit;

    int ok = f3_world_raycast(w, f3_v3(0.0f, 1.0f, -5.0f), f3_v3(0.0f, 0.0f, 1.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == sphere && fabsf(hit.distance - 4.5f) < 1e-3f && hit.normal.z < -0.999f,
          "sphere ray: hit %d dist %.4f", ok, ok ? hit.distance : 0.0f);
    ok = f3_world_raycast(w, f3_v3(3.0f, 1.0f, -5.0f), f3_v3(0.0f, 0.0f, 2.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == box && fabsf(hit.distance - (5.0f - 0.70710678f) / 2.0f) < 1e-3f,
          "rotated box ray: hit %d dist %.4f (direction of length 2)", ok, ok ? hit.distance : 0.0f);
    ok = f3_world_raycast(w, f3_v3(-3.0f, 1.2f, -5.0f), f3_v3(0.0f, 0.0f, 1.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == capsule && fabsf(hit.distance - 4.7f) < 1e-3f, "capsule side ray: dist %.4f", ok ? hit.distance : 0.0f);
    ok = f3_world_raycast(w, f3_v3(-3.0f, 5.0f, 0.0f), f3_v3(0.0f, -1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == capsule && fabsf(hit.distance - (5.0f - 1.8f)) < 1e-3f && hit.normal.y > 0.999f,
          "capsule cap ray: dist %.4f", ok ? hit.distance : 0.0f);
    ok = f3_world_raycast(w, f3_v3(1.5f, 5.0f, 1.5f), f3_v3(0.0f, -1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.triangle >= 0 && fabsf(hit.distance - 5.0f) < 1e-3f && hit.normal.y > 0.999f, "mesh ray: dist %.4f",
          ok ? hit.distance : 0.0f);
    ok = f3_world_raycast(w, f3_v3(1.5f, 5.0f, 1.5f), f3_v3(0.0f, 1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(!ok, "a ray pointing away should miss");
    ok = f3_world_raycast(w, f3_v3(0.0f, 1.0f, -5.0f), f3_v3(0.0f, 0.0f, 1.0f), 4.0f, NULL, &hit);
    CHECK(!ok, "a ray shorter than the distance should miss");
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

static void test_kinematic_platform(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *platform = add(w, F3_KINEMATIC, f3_box(f3_v3(2.0f, 0.1f, 2.0f)), f3_v3(0.0f, 1.0f, 0.0f), f3_q_identity());
    f3_body *rider = add(w, F3_DYNAMIC, f3_box(f3_v3(0.3f, 0.3f, 0.3f)), f3_v3(0.0f, 1.45f, 0.0f), f3_q_identity());
    run(w, 1.0f);
    f3_body_set_velocity(platform, f3_v3(1.0f, 0.0f, 0.0f), f3_v3_zero());
    run(w, 1.5f);
    CHECK(fabsf(rider->linear_velocity.x - 1.0f) < 0.05f, "rider moves at %.3f m/s, platform at 1", rider->linear_velocity.x);
    CHECK(fabsf(rider->position.x - platform->position.x) < 0.1f, "rider slipped %.3f m",
          rider->position.x - platform->position.x);
    CHECK(rider->awake, "a rider on a moving platform must not sleep");
    f3_world_destroy(w);
}

static void simulate_scene(float *out, int count)
{
    rng = 777u;
    f3_world *w = new_world();
    ground(w);
    f3_body *b[30];
    for (int i = 0; i < 30; i++) {
        f3_shape shape = i % 3 == 0 ? f3_sphere(0.3f) : i % 3 == 1 ? f3_box(f3_v3(0.3f, 0.2f, 0.4f)) : f3_capsule(0.2f, 0.3f);
        b[i] = add(w, F3_DYNAMIC, shape, f3_v3(frand(-1, 1), 1.0f + (float)i * 0.6f, frand(-1, 1)),
                   f3_q_axis_angle(f3_v3(frand(-1, 1), 1.0f, frand(-1, 1)), frand(0.0f, 3.0f)));
    }
    run(w, 4.0f);
    for (int i = 0; i < count / 7; i++) {
        float *o = &out[i * 7];
        o[0] = b[i]->position.x; o[1] = b[i]->position.y; o[2] = b[i]->position.z;
        o[3] = b[i]->orientation.x; o[4] = b[i]->orientation.y; o[5] = b[i]->orientation.z; o[6] = b[i]->orientation.w;
    }
    f3_world_destroy(w);
}

static void test_determinism(void)
{
    float a[30 * 7], b[30 * 7];
    simulate_scene(a, 30 * 7);
    simulate_scene(b, 30 * 7);
    CHECK(memcmp(a, b, sizeof a) == 0, "two runs of the same scene differ");
}

static void test_destroy_wakes(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_body *bottom = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(0.0f, 0.5f, 0.0f), f3_q_identity());
    f3_body *top = add(w, F3_DYNAMIC, f3_sphere(0.4f), f3_v3(0.0f, 1.4f, 0.0f), f3_q_identity());
    run(w, 3.0f);
    CHECK(!top->awake && !bottom->awake, "both should sleep");
    f3_world_destroy_body(w, bottom);
    run(w, 2.0f);
    CHECK(fabsf(top->position.y - 0.4f) < 0.02f, "the sphere should fall to the ground once its support is gone: y %.3f",
          top->position.y);
    f3_world_destroy(w);
}

/* a capsule character: X and Z locked, walked into the corner of a box and pushed at the head, stays upright */
static void test_upright_capsule(void)
{
    f3_world *w = new_world();
    ground(w);
    add(w, F3_STATIC, f3_box(f3_v3(1.0f, 0.5f, 1.0f)), f3_v3(1.6f, 0.5f, 0.6f), f3_q_identity());
    f3_body_def bd = f3_body_def_default();
    bd.shape = f3_capsule(0.4f, 0.5f);
    bd.position = f3_v3(0.0f, 0.9f, 0.0f);
    bd.lock_rotation = F3_LOCK_ROTATION_X | F3_LOCK_ROTATION_Z;
    bd.can_sleep = 0;
    f3_body *c = f3_world_create_body(w, &bd);
    float lowest = 1.0f;
    for (int i = 0; i < 180; i++) {
        f3_vec3 v = c->linear_velocity;
        v.x = 3.0f;
        v.z = 1.5f;
        f3_body_set_velocity(c, v, f3_v3(2.0f, c->angular_velocity.y, 2.0f)); /* x and z are thrown away */
        if (i % 30 == 0) f3_body_apply_impulse(c, f3_v3(0.0f, 0.0f, 400.0f), f3_body_to_world(c, f3_v3(0.0f, 0.9f, 0.0f)));
        f3_world_step(w, DT);
        lowest = f3_minf(lowest, axis_y(c).y);
    }
    CHECK(lowest > 0.9999f, "locked capsule tilted: lowest up.y %.5f", lowest);
    CHECK(c->angular_velocity.x == 0.0f && c->angular_velocity.z == 0.0f, "locked capsule turns about x or z: %g %g",
          c->angular_velocity.x, c->angular_velocity.z);
    CHECK(fabsf(c->position.y - 0.9f) < 0.03f, "capsule height %.3f, expected 0.9", c->position.y);
    CHECK(c->position.x > 3.0f, "capsule did not get past the box: x %.3f", c->position.x);

    /* still turns about Y: a torque gives it the angular acceleration of its own moment */
    f3_body_set_velocity(c, f3_v3_zero(), f3_v3_zero());
    c->angular_damping = 0.0f;
    f3_body_apply_force(c, f3_v3(0.0f, 0.0f, -10.0f), f3_add(c->position, f3_v3(1.0f, 0.0f, 0.0f)));
    f3_body_apply_force(c, f3_v3(0.0f, 0.0f, 10.0f), f3_sub(c->position, f3_v3(1.0f, 0.0f, 0.0f)));
    f3_world_step(w, DT);
    float expected = 20.0f / c->inertia_local.y * DT;
    CHECK(fabsf(c->angular_velocity.y - expected) < 0.02f * expected, "yaw rate %.4f, expected %.4f", c->angular_velocity.y,
          expected);

    /* freed, it falls over */
    f3_body_set_rotation_lock(c, 0);
    f3_body_apply_impulse(c, f3_v3(0.0f, 0.0f, 400.0f), f3_body_to_world(c, f3_v3(0.0f, 0.9f, 0.0f)));
    run(w, 3.0f);
    CHECK(fabsf(axis_y(c).y) < 0.05f, "a freed capsule should fall over: up.y %.3f", axis_y(c).y);
    f3_world_destroy(w);
}

/* a sphere that cannot turn slides down a ramp like a box, at g (sin - mu cos), instead of rolling */
static void test_locked_sphere_slides(void)
{
    const float slope = 30.0f * DEG, mu = 0.3f;
    f3_mesh *mesh = plane_mesh(8, 30.0f, slope);
    f3_world *w = new_world();
    f3_body_def bd = f3_body_def_default();
    bd.type = F3_STATIC;
    bd.shape = f3_mesh_shape(mesh);
    bd.friction = mu;
    f3_world_create_body(w, &bd);
    f3_vec3 n = f3_v3(sinf(slope), cosf(slope), 0.0f);
    bd = f3_body_def_default();
    bd.shape = f3_sphere(0.5f);
    bd.position = f3_scale(n, 0.5f);
    bd.friction = mu;
    bd.linear_damping = bd.angular_damping = 0.0f;
    bd.rolling_resistance = 0.05f; /* with nothing to roll, its solver step must not divide by zero */
    bd.lock_rotation = F3_LOCK_ROTATION;
    f3_body *s = f3_world_create_body(w, &bd);
    f3_vec3 start = s->position;
    run(w, 1.0f);
    float travelled = f3_len(f3_sub(s->position, start));
    float expected = 0.5f * 9.81f * (sinf(slope) - mu * cosf(slope));
    CHECK(fabsf(travelled - expected) < 0.08f * expected, "locked sphere slid %.3f m in 1 s, expected %.3f", travelled,
          expected);
    CHECK(f3_len2(s->angular_velocity) == 0.0f, "locked sphere turns: %g", f3_len(s->angular_velocity));
    CHECK(fabsf(s->orientation.w) == 1.0f, "locked sphere's orientation changed: w %.6f", s->orientation.w);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

/* one free axis that is not a principal axis of the tilted body: the moment about it is n.I.n, not 1 / n.I^-1.n */
static void test_locked_tilted_inertia(void)
{
    f3_world_def wd = f3_world_def_default();
    wd.gravity = f3_v3_zero();
    f3_world *w = f3_world_create(&wd);
    f3_body_def bd = f3_body_def_default();
    bd.shape = f3_box(f3_v3(0.5f, 0.2f, 1.0f));
    bd.orientation = f3_q_axis_angle(f3_v3(1, 0, 0), 30.0f * DEG);
    bd.angular_damping = 0.0f;
    bd.lock_rotation = F3_LOCK_ROTATION_X | F3_LOCK_ROTATION_Z;
    f3_body *b = f3_world_create_body(w, &bd);
    f3_vec3 local_y = f3_unrotate(b->orientation, f3_v3(0.0f, 1.0f, 0.0f));
    float moment = local_y.x * local_y.x * b->inertia_local.x + local_y.y * local_y.y * b->inertia_local.y +
                   local_y.z * local_y.z * b->inertia_local.z;
    f3_body_apply_impulse(b, f3_v3(0.0f, 0.0f, -100.0f), f3_v3(1.0f, 0.0f, 0.0f)); /* 100 N m s about +Y */
    float expected = 100.0f / moment;
    CHECK(fabsf(b->angular_velocity.y - expected) < 1e-4f * expected, "yaw rate %.5f, expected %.5f", b->angular_velocity.y,
          expected);
    run(w, 1.0f);
    /* turned about world Y by expected * 1 s, on top of the 30 degrees about X */
    f3_quat back = f3_q_mul(f3_q_axis_angle(f3_v3(0, 1, 0), -expected), b->orientation);
    f3_quat tilt = f3_q_axis_angle(f3_v3(1, 0, 0), 30.0f * DEG);
    float match = fabsf(back.x * tilt.x + back.y * tilt.y + back.z * tilt.z + back.w * tilt.w);
    CHECK(match > 0.99999f, "the body did not turn %.3f rad about world Y (match %.6f)", expected, match);
    f3_world_destroy(w);
}

int main(void)
{
    struct { const char *name; void (*run)(void); } tests[] = {
        { "sphere rests on a box", test_sphere_rests },
        { "box rests flat", test_box_rests_flat },
        { "stack of 8 boxes", test_box_stack },
        { "capsule lying down", test_capsule_lying },
        { "standing capsule falls over", test_capsule_falls_over },
        { "tilted box lands on a face", test_box_settles_flat },
        { "sphere rolls down a mesh ramp (5/7 g sin)", test_sphere_rolls_down_ramp },
        { "box friction on a mesh ramp", test_box_friction_on_ramp },
        { "restitution", test_restitution },
        { "elastic collision and momentum", test_momentum },
        { "capsule on capsule and on box", test_capsule_pairs },
        { "sphere, box and capsule resting on a mesh", test_resting_on_mesh },
        { "rolling resistance", test_rolling_resistance },
        { "60 mixed bodies on a terrain mesh", test_mixed_on_terrain },
        { "fast bodies do not tunnel", test_no_tunnelling },
        { "ray casts", test_raycast },
        { "kinematic platform", test_kinematic_platform },
        { "determinism", test_determinism },
        { "destroying a support wakes what rests on it", test_destroy_wakes },
        { "capsule character with locked tilt", test_upright_capsule },
        { "sphere with locked rotation slides", test_locked_sphere_slides },
        { "one free axis on a tilted body", test_locked_tilted_inertia },
    };
    int count = (int)(sizeof tests / sizeof tests[0]);
    for (int i = 0; i < count; i++) {
        int before = failures;
        printf("%-48s", tests[i].name);
        fflush(stdout);
        tests[i].run();
        printf("%s\n", failures == before ? "ok" : "");
    }
    printf("\n%d checks, %d failed\n", checks, failures);
    return failures ? 1 : 0;
}
