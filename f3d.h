/*
 * F3D - a small rigid body physics engine in C99.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 *
 *   - shapes: sphere, capsule, box (oriented) and triangle mesh (static or kinematic, with a BVH)
 *   - collision: every pair of sphere / capsule / box, and each of them against a mesh; contact manifolds of up
 *     to 4 points (box-box and box-triangle by SAT and face clipping), speculative contacts against tunnelling
 *   - solver: sequential impulses with warm starting, Coulomb friction (circular cone), restitution, Baumgarte
 *     position correction, substeps
 *   - joints: ball, hinge, slider, fixed and distance (rod, rope, spring), with limits, motors and friction
 *   - sweep and prune broadphase, islands that fall asleep and wake up together
 *   - ray casts against the whole world
 *
 * Conventions: right-handed, Y up, SI units (metres, kilograms, seconds). A capsule's axis is its local Y.
 *
 *   f3_world_def wd = f3_world_def_default();
 *   f3_world *world = f3_world_create(&wd);
 *   f3_body_def bd = f3_body_def_default();
 *   bd.type = F3_STATIC; bd.shape = f3_box(f3_v3(20, 0.5f, 20)); bd.position = f3_v3(0, -0.5f, 0);
 *   f3_world_create_body(world, &bd);
 *   bd.type = F3_DYNAMIC; bd.shape = f3_sphere(0.5f); bd.position = f3_v3(0, 5, 0);
 *   f3_body *ball = f3_world_create_body(world, &bd);
 *   for (;;) f3_world_step(world, 1.0f / 60.0f);   then read ball->position, ball->orientation
 */
#ifndef F3D_H
#define F3D_H

#include "f3d_math.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define F3_MAX_MANIFOLD_POINTS 4

/* ---- triangle meshes -------------------------------------------------------------------------------------- */

typedef struct f3_mesh f3_mesh;

/*
 * Copies the triangles and builds a bounding volume hierarchy over them. positions: 3 floats per vertex, stride
 * bytes apart (0 = tightly packed), so an r3_vertex array can be passed as it is. index_size: 2 (uint16_t) or 4
 * (uint32_t). Front faces are counter-clockwise; a mesh only collides from its front side, so other shapes cannot
 * get stuck inside it from behind. Returns NULL when out of memory.
 */
f3_mesh *f3_mesh_create(const float *positions, int stride, int vertex_count, const void *indices, int index_size,
                        int triangle_count);
void f3_mesh_destroy(f3_mesh *mesh);
int f3_mesh_triangle_count(const f3_mesh *mesh);

/* ---- shapes ----------------------------------------------------------------------------------------------- */

typedef enum { F3_SHAPE_SPHERE, F3_SHAPE_CAPSULE, F3_SHAPE_BOX, F3_SHAPE_MESH } f3_shape_type;

typedef struct {
    f3_shape_type type;
    float radius;          /* sphere, capsule */
    float half_height;     /* capsule: half the length of its core segment, along local Y (caps not included) */
    f3_vec3 half_extents;  /* box */
    const f3_mesh *mesh;   /* mesh: shared, must outlive the bodies that use it */
} f3_shape;

f3_shape f3_sphere(float radius);
f3_shape f3_capsule(float radius, float half_height);
f3_shape f3_box(f3_vec3 half_extents);
f3_shape f3_mesh_shape(const f3_mesh *mesh);

/* ---- bodies ----------------------------------------------------------------------------------------------- */

typedef enum {
    F3_STATIC,    /* never moves */
    F3_KINEMATIC, /* moved by its velocity, pushes dynamic bodies, nothing pushes it */
    F3_DYNAMIC    /* moved by forces and contacts; cannot have a mesh shape */
} f3_body_type;

/*
 * The world axes a dynamic body may not turn about, ORed together: its angular velocity keeps no component along
 * them and nothing (contacts, forces, impulses) can give it one. F3_LOCK_ROTATION_X | F3_LOCK_ROTATION_Z keeps a
 * standing capsule upright while it can still turn about Y (a character); F3_LOCK_ROTATION stops all turning.
 * Moving is not affected.
 */
enum {
    F3_LOCK_ROTATION_X = 1,
    F3_LOCK_ROTATION_Y = 2,
    F3_LOCK_ROTATION_Z = 4,
    F3_LOCK_ROTATION = 7
};

typedef struct {
    f3_body_type type;
    f3_shape shape;
    f3_vec3 position;
    f3_quat orientation;
    f3_vec3 linear_velocity, angular_velocity;
    float density;              /* kg / m^3; mass = density * volume */
    float friction, restitution;
    float linear_damping, angular_damping; /* fraction of the velocity lost per second */
    float rolling_resistance;   /* spheres and capsules: a torque of this * radius * contact force stops rolling */
    float gravity_scale;
    int lock_rotation;          /* F3_LOCK_ROTATION_* flags, dynamic bodies */
    int can_sleep;
    void *user;
} f3_body_def;

f3_body_def f3_body_def_default(void);

typedef struct f3_body {
    /* read freely; change through the functions below so the body wakes up */
    f3_body_type type;
    f3_shape shape;
    f3_vec3 position;
    f3_quat orientation;
    f3_vec3 linear_velocity, angular_velocity;
    float mass, inv_mass;
    f3_vec3 inertia_local;      /* principal moments */
    f3_vec3 inv_inertia_local;
    f3_mat3 inv_inertia_world;  /* with the locked axes taken out */
    int lock_rotation;
    float friction, restitution, linear_damping, angular_damping, rolling_resistance, gravity_scale;
    f3_vec3 force, torque;     /* accumulated by f3_body_apply_force, cleared every step */
    f3_vec3 aabb_min, aabb_max; /* world bounds, updated every step */
    int awake, can_sleep;
    float sleep_time;
    void *user;
    /* internal */
    int index, in_use, island;
    int joint_list;             /* the first of its joints, -1 for none */
    float speculative;          /* how far it can move in one substep: contacts are looked for that far out */
} f3_body;

void f3_body_wake(f3_body *body);
void f3_body_set_transform(f3_body *body, f3_vec3 position, f3_quat orientation);
void f3_body_set_velocity(f3_body *body, f3_vec3 linear, f3_vec3 angular);
void f3_body_set_rotation_lock(f3_body *body, int lock_rotation); /* F3_LOCK_ROTATION_* flags, 0 frees it */
void f3_body_apply_force(f3_body *body, f3_vec3 force, f3_vec3 world_point);
void f3_body_apply_impulse(f3_body *body, f3_vec3 impulse, f3_vec3 world_point);
f3_vec3 f3_body_point_velocity(const f3_body *body, f3_vec3 world_point);
f3_vec3 f3_body_to_world(const f3_body *body, f3_vec3 local_point);
f3_vec3 f3_body_to_local(const f3_body *body, f3_vec3 world_point);

/* ---- contacts --------------------------------------------------------------------------------------------- */

typedef struct {
    f3_vec3 point;             /* world, halfway between the surfaces */
    f3_vec3 local_a, local_b;  /* point in each body's frame (for matching against the last step) */
    float depth;               /* > 0 overlapping, < 0 a speculative contact that is still apart */
    float normal_impulse, tangent_impulse[2];
    /* solver data */
    f3_vec3 ra, rb;
    float normal_mass, tangent_mass[2], bias, restitution_bias;
} f3_contact;

typedef struct {
    f3_body *a, *b;
    int sub;                   /* the triangle for a mesh, otherwise 0 */
    f3_vec3 normal;            /* from a to b */
    f3_vec3 tangent[2];
    float friction, restitution;
    float rolling_resistance, rolling_radius;
    f3_vec3 rolling_impulse;
    int count;
    f3_contact points[F3_MAX_MANIFOLD_POINTS];
} f3_manifold;

/* ---- joints ----------------------------------------------------------------------------------------------- */

typedef enum {
    F3_JOINT_BALL,     /* the anchor stays one point on both bodies, turning is free: a chain link, a shoulder */
    F3_JOINT_HINGE,    /* a ball joint that turns only about the axis: a door, a wheel, an elbow */
    F3_JOINT_SLIDER,   /* no turning, moving only along the axis: a piston, a drawer, a lift */
    F3_JOINT_FIXED,    /* no moving and no turning: the two bodies move as one */
    F3_JOINT_DISTANCE  /* anchor and anchor_b keep their distance: a rod, a rope (with limits) or a spring */
} f3_joint_type;

/*
 * Everything is given in world space at the bodies' present poses; the joint keeps them as they are now (a hinge
 * angle and a slider's travel are 0 at creation). a is the parent and b the child: angles, travel, motors and the
 * reported force are b's, relative to a. a may be NULL, which joins b to the world.
 *   hinge:    limits are angles in radians, within -pi..pi; the motor turns b about the axis at motor_speed rad/s
 *             relative to a, with at most max_motor_force N m (positive: right-handed about the axis)
 *   slider:   limits are travel in metres along the axis; the motor moves b at motor_speed m/s, at most
 *             max_motor_force N
 *   distance: a rigid rod of length; with spring_hz > 0 a spring towards length instead; with enable_limit and no
 *             spring a rope, free between lower and upper (a spring can have limits too)
 *   ball:     enable_motor makes friction: it resists turning in any direction with up to max_motor_force N m
 *             (motor_speed is not used)
 * A motor with motor_speed 0 and a small max_motor_force is friction in the joint.
 */
typedef struct {
    f3_joint_type type;
    f3_body *a, *b;             /* a may be NULL: b is joined to the world */
    f3_vec3 anchor;             /* where they are joined (distance: the end on a) */
    f3_vec3 anchor_b;           /* distance: the end on b */
    f3_vec3 axis;               /* hinge: the axis it turns about; slider: the direction it moves along */
    int enable_limit;
    float lower, upper;         /* hinge: radians, slider: metres, distance: shortest and longest length */
    int enable_motor;
    float motor_speed, max_motor_force;
    float length;               /* distance: rest length, 0 = the distance between the anchors at creation */
    float spring_hz, spring_damping; /* distance: frequency (0 = rigid) and damping ratio (1 = critical) */
    int collide_connected;      /* 0: the two bodies do not collide with each other */
    void *user;
} f3_joint_def;

f3_joint_def f3_joint_def_default(void);

typedef struct f3_joint {
    /* read freely; change through the functions below so the bodies wake up */
    f3_joint_type type;
    f3_body *a, *b;             /* a is NULL for the world */
    f3_vec3 local_anchor_a, local_anchor_b;
    f3_vec3 local_axis_a, local_axis_b;
    f3_quat reference;          /* b's orientation in a's frame at creation */
    int enable_limit;
    float lower, upper;
    int enable_motor;
    float motor_speed, max_motor_force;
    float length, spring_hz, spring_damping;
    int collide_connected;
    f3_vec3 force, torque;      /* what the joint did to b in the last substep (a got the opposite): N, N m */
    void *user;
    /* internal */
    int index, in_use, next_a, next_b;
    f3_vec3 ra, rb, d, axis, perp[2];
    f3_mat3 point_mass, angular_mass;
    float perp_mass[3], axial_mass, spring_bias, spring_gamma, value, inv_h;
    f3_vec3 point_impulse, angular_impulse;
    float perp_impulse[2], axial_impulse, motor_impulse, lower_impulse, upper_impulse;
} f3_joint;

/* hinge: the angle b has turned about the axis since creation (-pi..pi); slider: how far it moved along the axis;
   distance: the distance between the anchors. 0 for other joints. */
float f3_joint_value(const f3_joint *joint);
void f3_joint_wake(f3_joint *joint);
void f3_joint_set_limit(f3_joint *joint, int enable, float lower, float upper);
void f3_joint_set_motor(f3_joint *joint, int enable, float speed, float max_force);
void f3_joint_set_spring(f3_joint *joint, float hz, float damping, float length); /* length <= 0 keeps it */

/* ---- world ------------------------------------------------------------------------------------------------ */

typedef struct {
    f3_vec3 gravity;
    int max_bodies;
    int max_joints;
    int substeps;               /* each f3_world_step runs this many steps of dt / substeps */
    int velocity_iterations;
    int relax_iterations;       /* after the positions move: take the push-out velocity back out of the bodies */
    int joint_iterations;       /* after the positions move: passes that correct the joints' errors in them */
    float contact_margin;       /* contacts start this far apart (speculative), metres */
    float baumgarte, linear_slop, max_correction_velocity;
    float restitution_threshold; /* slower impacts than this (m/s) do not bounce */
    float sleep_linear, sleep_angular, time_to_sleep;
} f3_world_def;

f3_world_def f3_world_def_default(void);

typedef struct f3_world f3_world;

typedef struct {
    f3_body *body;
    f3_vec3 point, normal;
    float distance;
    int triangle;              /* mesh hits, otherwise -1 */
} f3_raycast_hit;

typedef struct {
    int bodies, awake_bodies, pairs, manifolds, contacts, joints;
    double step_ms;
} f3_world_stats;

f3_world *f3_world_create(const f3_world_def *def);
void f3_world_destroy(f3_world *world);
/* NULL when the world is full or the definition is invalid (a dynamic mesh, a shape with no size) */
f3_body *f3_world_create_body(f3_world *world, const f3_body_def *def);
void f3_world_destroy_body(f3_world *world, f3_body *body);
void f3_world_clear(f3_world *world); /* destroys every body and joint */
void f3_world_step(f3_world *world, float dt);

/* NULL when the world has max_joints already or the definition is invalid (no dynamic body, a == b, no axis for
   a hinge or a slider, lower > upper). Destroying a body destroys its joints. */
f3_joint *f3_world_create_joint(f3_world *world, const f3_joint_def *def);
void f3_world_destroy_joint(f3_world *world, f3_joint *joint);

/* bodies (joints) in creation order, with gaps where they were destroyed (NULL) */
int f3_world_body_capacity(const f3_world *world);
f3_body *f3_world_body(f3_world *world, int index);
int f3_world_joint_capacity(const f3_world *world);
f3_joint *f3_world_joint(f3_world *world, int index);

/* the contacts of the last step */
const f3_manifold *f3_world_manifolds(const f3_world *world, int *count);
f3_world_stats f3_world_get_stats(const f3_world *world);

/* The closest hit along origin + direction * t, 0 <= t <= max_distance (direction need not be unit length; the
   distance is in units of its length). ignore may be NULL. Returns 1 on a hit. */
int f3_world_raycast(f3_world *world, f3_vec3 origin, f3_vec3 direction, float max_distance, const f3_body *ignore,
                     f3_raycast_hit *hit);
/* the same against one body */
int f3_body_raycast(const f3_body *body, f3_vec3 origin, f3_vec3 direction, float max_distance, f3_raycast_hit *hit);

#ifdef __cplusplus
}
#endif

#endif
