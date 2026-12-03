/*
 * F3D tests: resting contacts, stacking, rolling and sliding against analytic results, restitution, momentum,
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 * meshes, tunnelling, ray casts, sleeping, kinematic bodies, determinism, rotation locks, joints and vehicles.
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

/* ---- joints ----------------------------------------------------------------------------------------------- */

static f3_body *add_free(f3_world *w, f3_shape shape, f3_vec3 p, f3_quat q)
{
    f3_body_def bd = f3_body_def_default();
    bd.shape = shape;
    bd.position = p;
    bd.orientation = q;
    bd.linear_damping = bd.angular_damping = 0.0f;
    return f3_world_create_body(w, &bd);
}

static f3_joint *join(f3_world *w, f3_joint_type type, f3_body *a, f3_body *b, f3_vec3 anchor, f3_vec3 axis)
{
    f3_joint_def jd = f3_joint_def_default();
    jd.type = type;
    jd.a = a;
    jd.b = b;
    jd.anchor = anchor;
    jd.axis = axis;
    return f3_world_create_joint(w, &jd);
}

/* how far apart the joint's anchor points are on its two bodies */
static float joint_gap(const f3_joint *j)
{
    f3_vec3 pa = j->a ? f3_body_to_world(j->a, j->local_anchor_a) : j->local_anchor_a;
    f3_vec3 pb = f3_body_to_world(j->b, j->local_anchor_b);
    return f3_len(f3_sub(pb, pa));
}

/* the mean time between upward crossings of zero of a sampled signal, 0 if fewer than two */
typedef struct { float last, first_time, last_time; int crossings, started; } crossing_counter;

static void count_crossing(crossing_counter *c, float value, float time)
{
    if (c->started && c->last < 0.0f && value >= 0.0f) {
        float t = time - DT * value / (value - c->last);
        if (!c->crossings) c->first_time = t;
        c->last_time = t;
        c->crossings++;
    }
    c->last = value;
    c->started = 1;
}

static float mean_period(const crossing_counter *c)
{
    return c->crossings > 1 ? (c->last_time - c->first_time) / (float)(c->crossings - 1) : 0.0f;
}

/* a sphere on a ball joint to the world swings with the period of a physical pendulum, 2 pi sqrt(I / (m g L)) */
static void test_pendulum(void)
{
    const float L = 1.0f, r = 0.1f, angle = 10.0f * DEG;
    f3_world *w = new_world();
    f3_vec3 pivot = f3_v3(0.0f, 3.0f, 0.0f);
    f3_body *bob = add_free(w, f3_sphere(r), f3_add(pivot, f3_v3(L * sinf(angle), -L * cosf(angle), 0.0f)), f3_q_identity());
    bob->can_sleep = 0;
    f3_joint *j = join(w, F3_JOINT_BALL, NULL, bob, pivot, f3_v3_zero());
    CHECK(j != NULL, "no joint");
    crossing_counter c = { 0 };
    float worst = 0.0f;
    for (int i = 0; i < 600; i++) {
        f3_world_step(w, DT);
        count_crossing(&c, bob->position.x, (float)(i + 1) * DT);
        worst = f3_maxf(worst, fabsf(f3_len(f3_sub(bob->position, pivot)) - L));
    }
    float inertia = 0.4f * r * r + L * L; /* about the pivot, per unit mass */
    float expected = 2.0f * 3.14159265f * sqrtf(inertia / (9.81f * L)) * (1.0f + angle * angle / 16.0f);
    float period = mean_period(&c);
    CHECK(fabsf(period - expected) < 0.01f * expected, "pendulum period %.4f s, expected %.4f", period, expected);
    CHECK(worst < 0.003f, "pendulum length changed by %.4f m", worst);
    CHECK(fabsf(bob->position.z) < 1e-4f, "pendulum left its plane: z %.5f", bob->position.z);
    f3_world_destroy(w);
}

/* 12 capsules on ball joints, hung from the world, swing down onto the ground and come to rest */
static void test_chain(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_joint *joints[12];
    f3_body *link[12];
    const float half = 0.15f, r = 0.05f, step = 2.0f * (half + r);
    f3_quat flat = f3_q_axis_angle(f3_v3(0, 0, 1), 90.0f * DEG); /* capsule axis along x */
    for (int i = 0; i < 12; i++) {
        f3_body_def bd = f3_body_def_default();
        bd.shape = f3_capsule(r, half);
        bd.position = f3_v3(step * ((float)i + 0.5f), 2.0f, 0.0f);
        bd.orientation = flat;
        link[i] = f3_world_create_body(w, &bd);
        joints[i] = join(w, F3_JOINT_BALL, i ? link[i - 1] : NULL, link[i], f3_v3(step * (float)i, 2.0f, 0.0f), f3_v3_zero());
        /* links rub on each other: without it the hanging part swings for a minute */
        f3_joint_set_motor(joints[i], 1, 0.0f, 0.5f);
    }
    float worst = 0.0f, lowest = 10.0f;
    for (int s = 0; s < 600; s++) {
        f3_world_step(w, DT);
        for (int i = 0; i < 12; i++) {
            worst = f3_maxf(worst, joint_gap(joints[i]));
            lowest = f3_minf(lowest, link[i]->aabb_min.y);
        }
    }
    CHECK(worst < 0.02f, "a chain joint opened %.4f m", worst);
    CHECK(lowest > -0.03f, "the chain went %.3f m into the ground", -lowest);
    CHECK(finite3(link[11]->position) && link[11]->position.y < 0.2f, "the chain's end should lie on the ground: y %.3f",
          link[11]->position.y);
    run(w, 10.0f);
    CHECK(!link[0]->awake && !link[11]->awake, "the chain should fall asleep");
    f3_world_destroy(w);
}

/* a door on a vertical hinge: it turns only about the hinge, does not sag, and the angle can be read back */
static void test_hinge_door(void)
{
    f3_world *w = new_world();
    f3_body *frame = add(w, F3_STATIC, f3_box(f3_v3(0.05f, 1.0f, 0.05f)), f3_v3(0.0f, 1.0f, 0.0f), f3_q_identity());
    f3_body *door = add_free(w, f3_box(f3_v3(0.5f, 1.0f, 0.03f)), f3_v3(0.55f, 1.0f, 0.0f), f3_q_identity());
    f3_joint *hinge = join(w, F3_JOINT_HINGE, frame, door, f3_v3(0.05f, 1.0f, 0.0f), f3_v3(0, 1, 0));
    CHECK(hinge != NULL, "no hinge");
    f3_body_apply_impulse(door, f3_v3(0.0f, 0.0f, -20.0f), f3_v3(1.0f, 1.5f, 0.0f));
    float worst_gap = 0.0f, worst_tilt = 1.0f;
    for (int i = 0; i < 60; i++) {
        f3_world_step(w, DT);
        worst_gap = f3_maxf(worst_gap, joint_gap(hinge));
        worst_tilt = f3_minf(worst_tilt, axis_y(door).y);
    }
    f3_vec3 x = f3_rotate(door->orientation, f3_v3(1, 0, 0));
    float angle = atan2f(-x.z, x.x);
    float moment = door->inertia_local.y + door->mass * 0.5f * 0.5f, expected = 20.0f * 0.95f / moment * 1.0f;
    CHECK(fabsf(angle - expected) < 0.01f * expected, "the door turned %.4f rad in 1 s, expected %.4f", angle, expected);
    CHECK(fabsf(f3_joint_value(hinge) - angle) < 1e-3f, "hinge angle %.4f, the door turned %.4f", f3_joint_value(hinge), angle);
    CHECK(worst_gap < 0.005f, "the hinge opened %.4f m", worst_gap);
    CHECK(worst_tilt > 0.9995f, "the door tilted off its axis: up.y %.5f", worst_tilt);
    f3_world_destroy(w);
}

/* a lever on a hinge: a motor holds it against gravity only with the torque that takes; limits stop it */
static void test_hinge_motor_and_limits(void)
{
    f3_world *w = new_world();
    f3_shape bar = f3_box(f3_v3(0.5f, 0.05f, 0.05f));
    f3_body *held = add_free(w, bar, f3_v3(0.5f, 2.0f, 0.0f), f3_q_identity());
    f3_body *weak = add_free(w, bar, f3_v3(0.5f, 2.0f, 2.0f), f3_q_identity());
    f3_body *stopped = add_free(w, bar, f3_v3(0.5f, 2.0f, 4.0f), f3_q_identity());
    f3_body *wheel = add_free(w, f3_box(f3_v3(0.3f, 0.3f, 0.1f)), f3_v3(0.0f, 2.0f, 6.0f), f3_q_identity());
    float needed = held->mass * 9.81f * 0.5f; /* N m to hold a lever by its end */
    f3_joint *h1 = join(w, F3_JOINT_HINGE, NULL, held, f3_v3(0.0f, 2.0f, 0.0f), f3_v3(0, 0, 1));
    f3_joint *h2 = join(w, F3_JOINT_HINGE, NULL, weak, f3_v3(0.0f, 2.0f, 2.0f), f3_v3(0, 0, 1));
    f3_joint *h3 = join(w, F3_JOINT_HINGE, NULL, stopped, f3_v3(0.0f, 2.0f, 4.0f), f3_v3(0, 0, 1));
    f3_joint *h4 = join(w, F3_JOINT_HINGE, NULL, wheel, f3_v3(0.0f, 2.0f, 6.0f), f3_v3(0, 0, 1));
    f3_joint_set_motor(h1, 1, 0.0f, needed * 1.2f);
    f3_joint_set_motor(h2, 1, 0.0f, needed * 0.8f);
    f3_joint_set_limit(h3, 1, -0.5f, 0.5f);
    f3_joint_set_motor(h4, 1, 3.0f, 1000.0f);
    /* a ball joint at the centre of a spinning sphere: its friction slows it by torque / I */
    f3_body *ball = add_free(w, f3_sphere(0.3f), f3_v3(0.0f, 2.0f, 8.0f), f3_q_identity());
    f3_joint *socket = join(w, F3_JOINT_BALL, NULL, ball, ball->position, f3_v3_zero());
    float moment = ball->inertia_local.x;
    f3_joint_set_motor(socket, 1, 0.0f, moment * 1.0f);
    f3_vec3 spin = f3_scale(f3_normalize(f3_v3(1.0f, 2.0f, -1.0f)), 5.0f);
    f3_body_set_velocity(ball, f3_v3_zero(), spin);
    run(w, 1.0f);
    CHECK(fabsf(f3_len(ball->angular_velocity) - 4.0f) < 0.02f, "ball joint friction left %.3f rad/s, expected 4",
          f3_len(ball->angular_velocity));
    CHECK(f3_dot(ball->angular_velocity, spin) > 0.9999f * f3_len(ball->angular_velocity) * 5.0f,
          "ball joint friction turned the spin axis");
    run(w, 1.0f);
    CHECK(fabsf(f3_joint_value(h1)) < 0.01f, "a motor with 1.2x the torque let the lever drop to %.3f rad", f3_joint_value(h1));
    CHECK(f3_joint_value(h2) < -1.0f, "a motor with 0.8x the torque held the lever at %.3f rad", f3_joint_value(h2));
    CHECK(fabsf(f3_joint_value(h3) + 0.5f) < 0.02f, "the limit should stop the lever at -0.5 rad: %.3f", f3_joint_value(h3));
    CHECK(fabsf(wheel->angular_velocity.z - 3.0f) < 0.01f, "the motor turns the wheel at %.3f rad/s, not 3",
          wheel->angular_velocity.z);
    CHECK(fabsf(h1->torque.z - needed) < 0.02f * needed, "the holding motor's torque %.2f N m, expected %.2f", h1->torque.z,
          needed);
    CHECK(fabsf(h1->force.y - held->mass * 9.81f) < 0.02f * held->mass * 9.81f, "the hinge carries %.2f N, the lever weighs %.2f",
          h1->force.y, held->mass * 9.81f);
    f3_world_destroy(w);
}

/* two boxes welded into an L fall onto the ground and land as one body */
static void test_fixed(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_quat tilt = f3_q_axis_angle(f3_v3(1, 0, 1), 25.0f * DEG);
    f3_vec3 at = f3_v3(0.0f, 2.0f, 0.0f);
    f3_body *a = add(w, F3_DYNAMIC, f3_box(f3_v3(0.6f, 0.1f, 0.1f)), at, tilt);
    f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.1f, 0.4f, 0.1f)), f3_add(at, f3_rotate(tilt, f3_v3(0.5f, 0.5f, 0.0f))), tilt);
    f3_joint *weld = join(w, F3_JOINT_FIXED, a, b, f3_add(at, f3_rotate(tilt, f3_v3(0.5f, 0.1f, 0.0f))), f3_v3_zero());
    float worst_gap = 0.0f, worst_turn = 1.0f;
    for (int i = 0; i < 240; i++) {
        f3_world_step(w, DT);
        worst_gap = f3_maxf(worst_gap, joint_gap(weld));
        f3_quat rel = f3_q_mul(f3_q_conj(a->orientation), b->orientation);
        worst_turn = f3_minf(worst_turn, fabsf(rel.w));
    }
    CHECK(worst_gap < 0.01f, "the weld opened %.4f m", worst_gap);
    CHECK(worst_turn > cosf(0.5f * 1.0f * DEG), "the welded boxes turned %.2f degrees apart", 2.0f * acosf(worst_turn) / DEG);
    CHECK(!a->awake && !b->awake, "the welded pair should come to rest and sleep");
    CHECK(fabsf(a->position.y - 0.1f) < 0.02f, "the L should lie on its long arm: y %.3f", a->position.y);
    f3_world_destroy(w);
}

/* a box on a sloping slider moves along it at g sin, a limit stops it, a motor lifts at its speed */
static void test_slider(void)
{
    const float slope = 30.0f * DEG;
    f3_world *w = new_world();
    f3_vec3 down = f3_v3(cosf(slope), -sinf(slope), 0.0f);
    f3_body *free_box = add_free(w, f3_box(f3_v3(0.2f, 0.2f, 0.2f)), f3_v3(0.0f, 5.0f, 0.0f), f3_q_identity());
    f3_body *stopped = add_free(w, f3_box(f3_v3(0.2f, 0.2f, 0.2f)), f3_v3(0.0f, 5.0f, 2.0f), f3_q_identity());
    f3_body *lift = add_free(w, f3_box(f3_v3(0.2f, 0.2f, 0.2f)), f3_v3(0.0f, 5.0f, 4.0f), f3_q_identity());
    f3_joint *s1 = join(w, F3_JOINT_SLIDER, NULL, free_box, free_box->position, down);
    f3_joint *s2 = join(w, F3_JOINT_SLIDER, NULL, stopped, stopped->position, down);
    f3_joint *s3 = join(w, F3_JOINT_SLIDER, NULL, lift, lift->position, f3_v3(0, 1, 0));
    f3_joint_set_limit(s2, 1, -1.0f, 1.0f);
    f3_joint_set_motor(s3, 1, 0.5f, lift->mass * 9.81f * 2.0f);
    f3_body_apply_impulse(free_box, f3_v3(0.0f, 0.0f, 5.0f), f3_add(free_box->position, f3_v3(0.2f, 0.2f, 0.0f)));
    run(w, 1.0f);
    float expected = 0.5f * 9.81f * sinf(slope);
    CHECK(fabsf(f3_joint_value(s1) - expected) < 0.01f * expected, "slid %.3f m along the slider in 1 s, expected %.3f",
          f3_joint_value(s1), expected);
    f3_vec3 off = f3_sub(free_box->position, f3_scale(down, f3_joint_value(s1)));
    CHECK(f3_len(f3_sub(off, f3_v3(0.0f, 5.0f, 0.0f))) < 0.005f, "the box left the slider's line by %.4f m",
          f3_len(f3_sub(off, f3_v3(0.0f, 5.0f, 0.0f))));
    CHECK(fabsf(free_box->orientation.w) > 0.99999f, "a box on a slider turned: w %.6f", free_box->orientation.w);
    CHECK(fabsf(f3_joint_value(s2) - 1.0f) < 0.02f, "the limit should stop it at 1 m: %.3f", f3_joint_value(s2));
    CHECK(fabsf(lift->linear_velocity.y - 0.5f) < 0.01f, "the lift moves at %.3f m/s, not 0.5", lift->linear_velocity.y);
    f3_world_destroy(w);
}

/* a ball on a spring of f Hz bounces with that frequency about a stretch of g / (2 pi f)^2; damped, it rests there */
static void test_spring(void)
{
    const float hz = 1.0f, omega = 2.0f * 3.14159265f * hz, sag = 9.81f / (omega * omega);
    f3_world *w = new_world();
    f3_vec3 top = f3_v3(0.0f, 5.0f, 0.0f), top2 = f3_v3(3.0f, 5.0f, 0.0f);
    f3_body *ball = add_free(w, f3_sphere(0.1f), f3_v3(0.0f, 4.0f, 0.0f), f3_q_identity());
    f3_body *damped = add_free(w, f3_sphere(0.1f), f3_v3(3.0f, 4.0f, 0.0f), f3_q_identity());
    ball->can_sleep = 0;
    f3_joint_def jd = f3_joint_def_default();
    jd.type = F3_JOINT_DISTANCE;
    jd.b = ball;
    jd.anchor = top;
    jd.anchor_b = ball->position;
    jd.spring_hz = hz;
    jd.spring_damping = 0.0f;
    f3_joint *spring = f3_world_create_joint(w, &jd);
    jd.b = damped;
    jd.anchor = top2;
    jd.anchor_b = damped->position;
    jd.spring_damping = 1.0f;
    f3_joint *critical = f3_world_create_joint(w, &jd);
    CHECK(spring && fabsf(spring->length - 1.0f) < 1e-6f, "rest length %.4f, expected the 1 m between the anchors",
          spring ? spring->length : 0.0f);
    crossing_counter c = { 0 };
    float longest = 0.0f;
    for (int i = 0; i < 300; i++) {
        f3_world_step(w, DT);
        float stretch = f3_joint_value(spring) - 1.0f;
        count_crossing(&c, stretch - sag, (float)(i + 1) * DT);
        longest = f3_maxf(longest, stretch);
    }
    float period = mean_period(&c);
    CHECK(fabsf(period - 1.0f / hz) < 0.02f / hz, "spring period %.4f s, expected %.4f", period, 1.0f / hz);
    CHECK(fabsf(longest - 2.0f * sag) < 0.05f * 2.0f * sag, "the spring stretched to %.4f m, expected %.4f", longest,
          2.0f * sag);
    CHECK(fabsf(f3_joint_value(critical) - 1.0f - sag) < 0.01f * sag, "the damped spring rests stretched %.4f m, expected %.4f",
          f3_joint_value(critical) - 1.0f, sag);
    CHECK(fabsf(critical->force.y - damped->mass * 9.81f) < 0.01f * damped->mass * 9.81f,
          "the spring holds the ball up with %.2f N, it weighs %.2f", critical->force.y, damped->mass * 9.81f);
    f3_world_destroy(w);
}

/* a rope: slack, the ball falls freely; taut, it is held at the rope's length; a rigid rod keeps its length */
static void test_rope_and_rod(void)
{
    f3_world *w = new_world();
    f3_vec3 top = f3_v3(0.0f, 5.0f, 0.0f);
    f3_body *ball = add_free(w, f3_sphere(0.1f), f3_v3(0.0f, 4.0f, 0.0f), f3_q_identity());
    f3_body *rod_ball = add_free(w, f3_sphere(0.1f), f3_v3(2.0f, 5.0f, 0.0f), f3_q_identity());
    f3_joint_def jd = f3_joint_def_default();
    jd.type = F3_JOINT_DISTANCE;
    jd.b = ball;
    jd.anchor = top;
    jd.anchor_b = ball->position;
    jd.enable_limit = 1;
    jd.lower = 0.0f;
    jd.upper = 2.0f;
    f3_joint *rope = f3_world_create_joint(w, &jd);
    jd = f3_joint_def_default();
    jd.type = F3_JOINT_DISTANCE;
    jd.b = rod_ball;
    jd.anchor = f3_v3(1.0f, 5.0f, 0.0f);
    jd.anchor_b = rod_ball->position;
    f3_joint *rod = f3_world_create_joint(w, &jd);
    run(w, 0.3f);
    CHECK(fabsf(ball->linear_velocity.y + 9.81f * 0.3f) < 0.05f, "a slack rope should let the ball fall: vy %.3f",
          ball->linear_velocity.y);
    float longest = 0.0f, rod_worst = 0.0f;
    for (int i = 0; i < 240; i++) {
        f3_world_step(w, DT);
        longest = f3_maxf(longest, f3_joint_value(rope));
        rod_worst = f3_maxf(rod_worst, fabsf(f3_joint_value(rod) - 1.0f));
    }
    CHECK(longest < 2.02f, "the rope stretched to %.3f m", longest);
    CHECK(rod_worst < 0.005f, "the rod's length changed by %.4f m", rod_worst);
    run(w, 6.0f);
    CHECK(fabsf(ball->position.y - 3.0f) < 0.01f, "the ball should hang 2 m below: y %.3f", ball->position.y);
    f3_world_destroy(w);
}

/* jointed bodies do not collide with each other unless asked to */
static void test_collide_connected(void)
{
    f3_world_def wd = f3_world_def_default();
    wd.gravity = f3_v3_zero();
    f3_world *w = f3_world_create(&wd);
    f3_body *a = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(0.0f, 0.0f, 0.0f), f3_q_identity());
    f3_body *b = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(0.6f, 0.0f, 0.0f), f3_q_identity());
    f3_body *c = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(0.0f, 0.0f, 5.0f), f3_q_identity());
    f3_body *d = add(w, F3_DYNAMIC, f3_box(f3_v3(0.5f, 0.5f, 0.5f)), f3_v3(0.6f, 0.0f, 5.0f), f3_q_identity());
    join(w, F3_JOINT_BALL, a, b, f3_v3(0.3f, 0.0f, 0.0f), f3_v3_zero());
    f3_joint_def jd = f3_joint_def_default();
    jd.type = F3_JOINT_DISTANCE;
    jd.a = c;
    jd.b = d;
    jd.anchor = c->position;
    jd.anchor_b = d->position;
    jd.enable_limit = 1;
    jd.upper = 10.0f;
    jd.collide_connected = 1;
    f3_world_create_joint(w, &jd);
    f3_world_step(w, DT);
    int count, ab = 0, cd = 0;
    const f3_manifold *m = f3_world_manifolds(w, &count);
    for (int i = 0; i < count; i++) {
        if ((m[i].a == a && m[i].b == b) || (m[i].a == b && m[i].b == a)) ab++;
        if ((m[i].a == c && m[i].b == d) || (m[i].a == d && m[i].b == c)) cd++;
    }
    CHECK(ab == 0, "bodies on a joint collided");
    CHECK(cd == 1, "bodies with collide_connected did not collide");
    run(w, 1.0f);
    CHECK(f3_len(f3_sub(b->position, a->position)) < 0.61f, "the jointed boxes were pushed apart");
    CHECK(d->position.x - c->position.x > 0.95f, "collide_connected boxes still overlap: %.3f apart", d->position.x - c->position.x);
    f3_world_destroy(w);
}

/* a chain sleeps as one island, wakes as one, and destroying a link destroys its joints */
static void test_joint_islands(void)
{
    f3_world *w = new_world();
    f3_body *link[3];
    f3_joint *joint[3];
    for (int i = 0; i < 3; i++) {
        link[i] = add(w, F3_DYNAMIC, f3_sphere(0.1f), f3_v3(0.0f, 4.0f - 0.5f * (float)(i + 1), 0.0f), f3_q_identity());
        joint[i] = join(w, F3_JOINT_BALL, i ? link[i - 1] : NULL, link[i], f3_v3(0.0f, 4.0f - 0.5f * (float)i, 0.0f),
                        f3_v3_zero());
    }
    run(w, 3.0f);
    CHECK(!link[0]->awake && !link[2]->awake, "a hanging chain should sleep");
    f3_body_apply_impulse(link[2], f3_v3(1.0f, 0.0f, 0.0f), link[2]->position);
    f3_world_step(w, DT);
    CHECK(link[0]->awake && link[1]->awake, "pushing the end should wake the whole chain");
    CHECK(link[0]->linear_velocity.x > 0.0f, "the top link should move with the end");
    f3_world_destroy_body(w, link[1]);
    CHECK(f3_world_joint(w, joint[1]->index) == NULL && f3_world_joint(w, joint[2]->index) == NULL &&
              f3_world_joint(w, joint[0]->index) == joint[0], "destroying a link should destroy its two joints only");
    CHECK(f3_world_get_stats(w).joints == 3, "stats are from the last step");
    run(w, 1.0f);
    CHECK(f3_world_get_stats(w).joints == 1, "%d joints left, expected 1", f3_world_get_stats(w).joints);
    CHECK(link[2]->position.y < 0.0f, "the end should fall once its link is gone: y %.3f", link[2]->position.y);
    CHECK(fabsf(link[0]->position.y - 3.5f) < 0.01f, "the top link should still hang: y %.3f", link[0]->position.y);
    f3_world_def wd = f3_world_def_default();
    wd.max_joints = 1;
    f3_world *small = f3_world_create(&wd);
    f3_body *s = add(small, F3_DYNAMIC, f3_sphere(0.1f), f3_v3_zero(), f3_q_identity());
    CHECK(join(small, F3_JOINT_HINGE, NULL, s, f3_v3_zero(), f3_v3_zero()) == NULL, "a hinge with no axis is invalid");
    CHECK(join(small, F3_JOINT_BALL, s, s, f3_v3_zero(), f3_v3_zero()) == NULL, "a body cannot be joined to itself");
    CHECK(join(small, F3_JOINT_BALL, NULL, s, f3_v3_zero(), f3_v3_zero()) != NULL, "the first joint should fit");
    CHECK(join(small, F3_JOINT_BALL, NULL, s, f3_v3_zero(), f3_v3_zero()) == NULL, "a full world should refuse a joint");
    f3_world_destroy(small);
    f3_world_destroy(w);
}

/* ---- vehicles --------------------------------------------------------------------------------------------- */

#define CAR_MASS 1000.0f
#define CAR_MU 0.7745967f /* sqrt(tyre 1.0 * ground 0.6) */

/* a 1000 kg box car, 4 m long, on default wheels 2.8 m apart: 0 front left, 1 front right, 2 rear left, 3 rear right.
   On flat ground at y = 0 its centre rests at 0.4 (radius) + 0.3 (rest length) - sag + 0.2 (the mounts' depth). */
static f3_vehicle *add_car(f3_world *w, f3_vec3 p, f3_quat q)
{
    f3_body_def bd = f3_body_def_default();
    bd.shape = f3_box(f3_v3(0.9f, 0.25f, 2.0f));
    bd.density = CAR_MASS / (1.8f * 0.5f * 4.0f);
    bd.position = p;
    bd.orientation = q;
    bd.linear_damping = bd.angular_damping = 0.0f;
    f3_vehicle_def vd = f3_vehicle_def_default();
    vd.chassis = f3_world_create_body(w, &bd);
    vd.wheel_count = 4;
    for (int i = 0; i < 4; i++) vd.wheels[i].position = f3_v3(i & 1 ? -0.8f : 0.8f, -0.2f, i < 2 ? 1.4f : -1.4f);
    return f3_world_create_vehicle(w, &vd);
}

static float car_rest_y(const f3_vehicle *v)
{
    return 0.4f + 0.3f - CAR_MASS * 9.81f / 4.0f / v->wheels[0].stiffness + 0.2f;
}

/* rolling: every wheel's tyre surface moves with the ground, 4 wheels spinning up with the car */
static void car_rolling(f3_vehicle *v, float speed)
{
    f3_vec3 fwd = f3_rotate(v->chassis->orientation, v->forward);
    f3_body_set_velocity(v->chassis, f3_scale(fwd, speed), f3_v3_zero());
    for (int i = 0; i < v->wheel_count; i++) v->wheels[i].spin = speed / v->wheels[i].radius;
}

/* the chassis bounces on 4 springs at sqrt(4 k / m), settles at its sag, sleeps, and wakes when driven */
static void test_vehicle_suspension(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_vehicle *v = add_car(w, f3_v3(0.0f, 0.88f, 0.0f), f3_q_identity());
    CHECK(v != NULL, "the car should be created");
    if (!v) return;
    f3_body *c = v->chassis;
    for (int i = 0; i < 4; i++) v->wheels[i].damping = 0.0f;
    float rest = car_rest_y(v), k = v->wheels[0].stiffness;
    crossing_counter cc = { 0 };
    for (int s = 0; s < 240; s++) {
        f3_world_step(w, DT);
        count_crossing(&cc, c->position.y - rest, (float)(s + 1) * DT);
    }
    float expected = 2.0f * 3.14159265f / sqrtf(4.0f * k / CAR_MASS), period = mean_period(&cc);
    CHECK(fabsf(period - expected) < 0.02f * expected, "bounce period %.4f s, expected %.4f", period, expected);

    for (int i = 0; i < 4; i++) v->wheels[i].damping = 2500.0f;
    run(w, 3.0f);
    CHECK(fabsf(c->position.y - rest) < 0.002f, "the chassis rests at y %.4f, expected %.4f", c->position.y, rest);
    float total = 0.0f;
    for (int i = 0; i < 4; i++) {
        total += v->wheels[i].suspension_force;
        f3_vec3 p;
        f3_quat q;
        f3_vehicle_wheel_transform(v, i, &p, &q);
        CHECK(v->wheels[i].contact && fabsf(p.y - 0.4f) < 0.002f, "wheel %d centre at y %.4f, expected its radius", i, p.y);
    }
    CHECK(fabsf(total - CAR_MASS * 9.81f) < 0.005f * CAR_MASS * 9.81f, "the springs carry %.0f N, the car weighs %.0f",
          total, CAR_MASS * 9.81f);
    run(w, 2.0f);
    CHECK(!c->awake, "a parked car should fall asleep");
    v->wheels[2].drive_torque = 50.0f;
    f3_world_step(w, DT);
    CHECK(c->awake, "driving a wheel should wake the car");
    v->wheels[2].drive_torque = 0.0f;
    v->wheels[2].brake_torque = 100.0f;
    run(w, 4.0f);
    CHECK(!c->awake, "the car should fall asleep again");
    v->wheels[0].steering = 0.3f;
    f3_world_step(w, DT);
    CHECK(c->awake, "steering should wake the car");
    f3_world_destroy(w);
}

/* rear-wheel drive below the grip: a = 2 T / r / (m + 4 I / r^2), every wheel rolling */
static void test_vehicle_drive(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_vehicle *v = add_car(w, f3_v3(0.0f, 0.82f, 0.0f), f3_q_identity());
    f3_body *c = v->chassis;
    run(w, 1.0f);
    const float torque = 600.0f, r = v->wheels[0].radius, inertia = v->wheels[0].inertia;
    v->wheels[2].drive_torque = v->wheels[3].drive_torque = torque;
    run(w, 2.0f);
    float a = 2.0f * torque / r / (CAR_MASS + 4.0f * inertia / (r * r)), speed = f3_vehicle_speed(v);
    CHECK(fabsf(speed - 2.0f * a) < 0.02f * 2.0f * a, "speed %.3f m/s after 2 s, expected %.3f", speed, 2.0f * a);
    CHECK(c->position.z > 5.0f && fabsf(c->position.x) < 0.01f, "the car should drive straight along +z: (%.3f, %.3f)",
          c->position.x, c->position.z);
    for (int i = 0; i < 4; i++)
        CHECK(fabsf(v->wheels[i].spin * r - speed) < 0.05f, "wheel %d should roll: surface %.3f m/s, car %.3f", i,
              v->wheels[i].spin * r, speed);
    float spin_up = -inertia * a / (r * r); /* a free wheel is spun up by the ground pulling back on it */
    CHECK(v->wheels[2].longitudinal_force > 0.0f, "the ground should push the driven wheels forward (%.0f N)",
          v->wheels[2].longitudinal_force);
    CHECK(fabsf(v->wheels[0].longitudinal_force - spin_up) < 0.05f * -spin_up,
          "a free wheel takes %.1f N to spin up, expected %.1f", v->wheels[0].longitudinal_force, spin_up);
    CHECK(v->wheels[2].suspension_force > v->wheels[0].suspension_force, "accelerating moves weight to the rear");
    f3_world_destroy(w);
}

/* locked wheels skid to a stop in v^2 / (2 mu g); too much torque spins the wheels instead of the car */
static void test_vehicle_grip(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_vehicle *v = add_car(w, f3_v3(0.0f, 0.82f, 0.0f), f3_q_identity());
    f3_body *c = v->chassis;
    run(w, 1.0f);
    const float v0 = 15.0f;
    car_rolling(v, v0);
    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 5000.0f;
    float z0 = c->position.z;
    int steps = 0, locked = 1;
    while (f3_vehicle_speed(v) > 0.001f && steps < 600) {
        f3_world_step(w, DT);
        if (++steps == 30)
            for (int i = 0; i < 4; i++) locked &= fabsf(v->wheels[i].spin) < 0.01f;
    }
    float expected = v0 * v0 / (2.0f * CAR_MU * 9.81f), distance = c->position.z - z0;
    CHECK(locked, "a 5000 N m brake should lock the wheels");
    CHECK(fabsf(distance - expected) < 0.03f * expected, "skidded %.2f m, expected %.2f", distance, expected);

    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 0.0f;
    v->wheels[2].drive_torque = v->wheels[3].drive_torque = 3000.0f;
    run(w, 0.5f);
    float speed = f3_vehicle_speed(v), surface = v->wheels[2].spin * v->wheels[2].radius;
    CHECK(surface > speed + 1.0f, "3000 N m should spin the rear wheels: surface %.2f m/s, car %.2f", surface, speed);
    CHECK(v->wheels[2].longitudinal_slip > 1.0f, "a spinning wheel reports its slip (%.2f m/s)", v->wheels[2].longitudinal_slip);
    CHECK(speed < 0.5f * CAR_MU * 9.81f, "the car cannot accelerate faster than its grip: %.2f m/s in 0.5 s", speed);
    f3_world_destroy(w);
}

/* with Ackermann steering for a 10 m radius the car turns at speed / 10 rad/s; too fast, it slides */
static void test_vehicle_cornering(void)
{
    f3_world *w = new_world();
    ground(w);
    f3_vehicle *v = add_car(w, f3_v3(0.0f, 0.82f, 0.0f), f3_q_identity());
    f3_body *c = v->chassis;
    run(w, 1.0f);
    const float radius = 10.0f, base = 2.8f, track = 1.6f;
    v->wheels[0].steering = atanf(base / (radius - 0.5f * track)); /* left turn: the left wheel is inside */
    v->wheels[1].steering = atanf(base / (radius + 0.5f * track));
    car_rolling(v, 4.0f);
    run(w, 1.5f);
    float speed = f3_vehicle_speed(v), yaw = c->angular_velocity.y;
    CHECK(fabsf(yaw / speed - 1.0f / radius) < 0.03f / radius, "turning at %.4f rad/s at %.3f m/s: radius %.2f m, expected %.1f",
          yaw, speed, speed / yaw, radius);
    CHECK(c->position.x > 0.5f, "a left turn heads towards +x (the left): x %.3f", c->position.x);
    for (int i = 0; i < 4; i++)
        CHECK(v->wheels[i].lateral_force > 0.0f, "every tyre should push the car to the left: wheel %d %.0f N", i,
              v->wheels[i].lateral_force);

    car_rolling(v, 20.0f);
    float most = 0.0f;
    for (int s = 0; s < 60; s++) {
        f3_vec3 before = c->linear_velocity;
        f3_world_step(w, DT);
        f3_vec3 change = f3_scale(f3_sub(c->linear_velocity, before), 1.0f / DT);
        float horizontal = sqrtf(change.x * change.x + change.z * change.z);
        if (s > 2 && horizontal > most) most = horizontal;
    }
    CHECK(most < 1.03f * CAR_MU * 9.81f, "at 20 m/s the tyres cannot turn the car harder than their grip: %.2f m/s^2 (%.2f)",
          most, CAR_MU * 9.81f);
    CHECK(fabsf(v->wheels[0].lateral_slip) > 0.5f, "the sliding front reports its slip (%.2f m/s)", v->wheels[0].lateral_slip);
    f3_world_destroy(w);
}

/* braked, the car holds on a 20 degree mesh slope; released, it rolls down at g sin / (1 + 4 I / (m r^2)) */
static void test_vehicle_slope(void)
{
    f3_world *w = new_world();
    const float slope = 20.0f * DEG;
    f3_mesh *mesh = plane_mesh(10, 40.0f, slope);
    add(w, F3_STATIC, f3_mesh_shape(mesh), f3_v3_zero(), f3_q_identity());
    f3_quat q = f3_q_mul(f3_q_axis_angle(f3_v3(0, 0, 1), -slope), f3_q_axis_angle(f3_v3(0, 1, 0), 90.0f * DEG));
    f3_vehicle *v = add_car(w, f3_v3(0.85f * sinf(slope), 0.85f * cosf(slope), 0.0f), q);
    f3_body *c = v->chassis;
    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 3000.0f;
    run(w, 1.5f);
    f3_vec3 p0 = c->position;
    run(w, 2.0f);
    float moved = f3_len(f3_sub(c->position, p0));
    CHECK(moved < 0.02f, "a braked car should hold on 20 degrees: moved %.4f m", moved);
    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 0.0f;
    float r = v->wheels[0].radius, s0 = f3_vehicle_speed(v);
    run(w, 1.0f);
    float a = 9.81f * sinf(slope) / (1.0f + 4.0f * v->wheels[0].inertia / (CAR_MASS * r * r));
    float speed = f3_vehicle_speed(v) - s0;
    CHECK(fabsf(speed - a) < 0.03f * a, "rolled down to %.3f m/s in 1 s, expected %.3f", speed, a);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

/* over a bumpy mesh, steering: the car stays on its wheels and its numbers stay finite */
static void test_vehicle_terrain(void)
{
    f3_world *w = new_world();
    f3_mesh *mesh = terrain_mesh(40, 60.0f);
    add(w, F3_STATIC, f3_mesh_shape(mesh), f3_v3_zero(), f3_q_identity());
    f3_vehicle *v = add_car(w, f3_v3(0.0f, terrain_height(0.0f, 0.0f) + 1.2f, 0.0f), f3_q_identity());
    f3_body *c = v->chassis;
    v->wheels[2].drive_torque = v->wheels[3].drive_torque = 400.0f;
    int ok = 1, grounded = 0;
    for (int s = 0; s < 360; s++) {
        v->wheels[0].steering = v->wheels[1].steering = 0.25f * sinf((float)s * DT * 1.5f);
        f3_world_step(w, DT);
        ok &= finite3(c->position) && finite3(c->linear_velocity) && finite3(c->angular_velocity);
        for (int i = 0; i < 4; i++) grounded += v->wheels[i].contact;
    }
    CHECK(ok, "the car's state should stay finite");
    CHECK(axis_y(c).y > 0.7f, "the car should stay on its wheels: up.y %.3f", axis_y(c).y);
    CHECK(grounded > 360 * 4 * 6 / 10, "the wheels should touch the terrain most of the time (%d of %d)", grounded, 360 * 4);
    CHECK(f3_len(f3_v3(c->position.x, 0.0f, c->position.z)) > 10.0f, "the car should have driven away: (%.2f, %.2f)",
          c->position.x, c->position.z);
    f3_world_destroy(w);
    f3_mesh_destroy(mesh);
}

/* a car parked on a dynamic platform sleeps with it, falls when it is destroyed; validation and destroying */
static void test_vehicle_world(void)
{
    f3_world *w = new_world();
    f3_body *floor = ground(w);
    f3_body *deck = add(w, F3_DYNAMIC, f3_box(f3_v3(2.0f, 0.25f, 3.0f)), f3_v3(0.0f, 0.25f, 0.0f), f3_q_identity());
    f3_vehicle *v = add_car(w, f3_v3(0.0f, 0.5f + 0.82f, 0.0f), f3_q_identity());
    f3_body *c = v->chassis;
    run(w, 4.0f);
    CHECK(v->wheels[0].ground == deck && v->wheels[3].ground == deck, "the car should stand on the platform");
    CHECK(!c->awake && !deck->awake, "car and platform should sleep together");
    f3_body_apply_impulse(deck, f3_v3(100.0f, 0.0f, 0.0f), deck->position);
    f3_world_step(w, DT);
    CHECK(c->awake, "pushing the platform should wake the car on it");
    run(w, 3.0f);
    f3_world_destroy_body(w, deck);
    CHECK(!v->wheels[0].contact && v->wheels[0].ground == NULL, "no wheel should stand on a destroyed body");
    run(w, 2.0f);
    CHECK(v->wheels[0].ground == floor && fabsf(c->position.y - car_rest_y(v)) < 0.01f,
          "the car should land on the floor: y %.3f", c->position.y);
    CHECK(f3_world_get_stats(w).vehicles == 1, "%d vehicles, expected 1", f3_world_get_stats(w).vehicles);
    int index = v->index;
    f3_world_destroy_body(w, c);
    CHECK(f3_world_vehicle(w, index) == NULL, "destroying the chassis should destroy the vehicle");

    f3_world_def wd = f3_world_def_default();
    wd.max_vehicles = 1;
    f3_world *small = f3_world_create(&wd);
    f3_body *box = add(small, F3_DYNAMIC, f3_box(f3_v3(1, 0.3f, 2)), f3_v3_zero(), f3_q_identity());
    f3_body *wall = add(small, F3_STATIC, f3_box(f3_v3(1, 1, 1)), f3_v3(5, 0, 0), f3_q_identity());
    f3_vehicle_def vd = f3_vehicle_def_default();
    vd.wheel_count = 4;
    vd.chassis = wall;
    CHECK(f3_world_create_vehicle(small, &vd) == NULL, "a static chassis is invalid");
    vd.chassis = box;
    vd.wheel_count = 0;
    CHECK(f3_world_create_vehicle(small, &vd) == NULL, "a vehicle needs wheels");
    vd.wheel_count = F3_MAX_WHEELS + 1;
    CHECK(f3_world_create_vehicle(small, &vd) == NULL, "too many wheels");
    vd.wheel_count = 4;
    vd.wheels[3].radius = 0.0f;
    CHECK(f3_world_create_vehicle(small, &vd) == NULL, "a wheel with no radius is invalid");
    vd.wheels[3].radius = 0.4f;
    vd.forward = f3_v3(0, 2, 0);
    CHECK(f3_world_create_vehicle(small, &vd) == NULL, "forward cannot be along up");
    vd.forward = f3_v3(1, 1, 0);
    f3_vehicle *ok = f3_world_create_vehicle(small, &vd);
    CHECK(ok && fabsf(f3_dot(ok->forward, ok->up)) < 1e-6f && fabsf(f3_len(ok->forward) - 1.0f) < 1e-6f,
          "forward should be made perpendicular to up and unit length");
    CHECK(f3_world_create_vehicle(small, &vd) == NULL, "a full world should refuse a vehicle");
    f3_world_destroy(small);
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
        { "pendulum period (ball joint)", test_pendulum },
        { "chain of 12 links onto the ground", test_chain },
        { "door on a hinge", test_hinge_door },
        { "hinge motor torque and limits", test_hinge_motor_and_limits },
        { "fixed joint: welded L lands as one", test_fixed },
        { "slider at g sin, limit and motor", test_slider },
        { "spring frequency and sag", test_spring },
        { "rope and rod", test_rope_and_rod },
        { "jointed bodies do not collide", test_collide_connected },
        { "joint islands, destroying a link", test_joint_islands },
        { "vehicle suspension: bounce, sag, sleep", test_vehicle_suspension },
        { "vehicle drive: acceleration and rolling", test_vehicle_drive },
        { "vehicle grip: skid distance, wheelspin", test_vehicle_grip },
        { "vehicle cornering radius and sliding", test_vehicle_cornering },
        { "vehicle on a slope: brake hold, roll", test_vehicle_slope },
        { "vehicle over a terrain mesh", test_vehicle_terrain },
        { "vehicle on a platform, validation", test_vehicle_world },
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
