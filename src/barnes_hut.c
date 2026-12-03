/* Derived from original/galaxy/barnes_hut.c; the original is preserved. */
#include "barnes_hut.h"
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

int N, time_steps;
const double dt = 1e-3, epsilon = 1e-1, grav = 0.04;
double *x, *y, *u, *v, *force_x, *force_y, *mass;
struct node_t *root;
static int profile_enabled;
static double tree_seconds, aggregate_seconds, force_seconds;
static double integrate_seconds, free_seconds;

static void fail(const char *message) {
    fprintf(stderr, "Error: %s\n", message);
    exit(EXIT_FAILURE);
}

static double wall_seconds(void) {
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) fail("monotonic clock unavailable");
    return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
}

static void record_phase(double *total, double *start) {
    if (profile_enabled) {
        double stop = wall_seconds();
        *total += stop - *start;
        *start = stop;
    }
}

static void *allocate(size_t count, size_t size) {
    void *memory = calloc(count, size);
    if (!memory) fail("could not allocate particle arrays");
    return memory;
}

static int parse_steps(const char *value) {
    char *end;
    errno = 0;
    long steps = strtol(value, &end, 10);
    if (errno || end == value || *end || steps < 0 || steps > INT_MAX)
        fail("--steps requires an integer between 0 and INT_MAX");
    return (int)steps;
}

static void read_case(const char *filename) {
    FILE *input = filename ? fopen(filename, "r") : stdin;
    if (!input) fail("could not open input file");
    long count;
    if (fscanf(input, "%ld", &count) != 1 || count < 1 || count > INT_MAX)
        fail("invalid number of particles");
    N = (int)count;
    x = allocate((size_t)N, sizeof(double));
    y = allocate((size_t)N, sizeof(double));
    u = allocate((size_t)N, sizeof(double));
    v = allocate((size_t)N, sizeof(double));
    force_x = allocate((size_t)N, sizeof(double));
    force_y = allocate((size_t)N, sizeof(double));
    mass = allocate((size_t)N, sizeof(double));
    for (int i = 0; i < N; ++i) {
        if (fscanf(input, "%lf %lf %lf %lf %lf", &mass[i], &x[i], &y[i], &u[i], &v[i]) != 5)
            fail("invalid particle record");
        if (!isfinite(mass[i]) || mass[i] <= 0 || !isfinite(x[i]) || !isfinite(y[i]) ||
            !isfinite(u[i]) || !isfinite(v[i]) || x[i] < 0 || x[i] > 1 || y[i] < 0 || y[i] > 1)
            fail("particles require finite values, positive mass and positions in [0,1]");
    }
    long steps;
    if (fscanf(input, "%ld", &steps) != 1 || steps < 0 || steps > INT_MAX)
        fail("invalid or missing number of time steps");
    time_steps = (int)steps;
    int trailing;
    while ((trailing = fgetc(input)) != EOF)
        if (!isspace((unsigned char)trailing)) fail("unexpected data after time steps");
    if (ferror(input)) fail("could not read input");
    if (filename && fclose(input) != 0) fail("could not close input file");
}

static void free_case(void) {
    free(x); free(y); free(u); free(v);
    free(force_x); free(force_y); free(mass);
}

static void write_state(const char *filename) {
    FILE *output = fopen(filename, "w");
    if (!output) fail("could not create state file");
    fprintf(output, "%d %d\n", N, time_steps);
    for (int i = 0; i < N; ++i) {
        if (!isfinite(x[i]) || !isfinite(y[i]) || !isfinite(u[i]) || !isfinite(v[i]))
            fail("non-finite simulation state");
        fprintf(output, "%.17g %.17g %.17g %.17g\n", x[i], y[i], u[i], v[i]);
    }
    if (fclose(output) != 0) fail("could not write complete state file");
}

/*
 * Updates the positions of the particles of a time step.
 */
void time_step(void) {
  double phase_start = profile_enabled ? wall_seconds() : 0;
  //Allocate memory for root
  root = malloc(sizeof(struct node_t));
  if (!root) fail("could not allocate tree root");
  set_node(root);
  root->depth = 0;
  root->min_x = 0; root->max_x = 1; root->min_y = 0; root->max_y = 1;

  //Put particles in tree
  for(int i = 0; i < N; i++) {
    put_particle_in_tree(i, root);
  }

  record_phase(&tree_seconds, &phase_start);

  //Calculate mass and center of mass
  calculate_mass(root);
  calculate_center_of_mass_x(root);
  calculate_center_of_mass_y(root);

  record_phase(&aggregate_seconds, &phase_start);

  //Calculate forces
  update_forces();

  record_phase(&force_seconds, &phase_start);

  // Each particle is updated only after every force has been computed.
#ifdef _OPENMP
#pragma omp parallel for default(none) shared(N, x, y, u, v, force_x, force_y, mass) schedule(static)
#endif
  //Update velocities and positions
  for(int i = 0; i < N; i++) {
    double ax = force_x[i]/mass[i];
    double ay = force_y[i]/mass[i];
    u[i] += ax*dt;
    v[i] += ay*dt;
    x[i] += u[i]*dt;
    y[i] += v[i]*dt;

    /* This of course doesn't make any sense physically,
     * but makes sure that the particles stay within the
     * bounds. Normally the particles won't leave the
     * area anyway.
     */
    bounce(&x[i], &y[i], &u[i], &v[i]);
  }

  record_phase(&integrate_seconds, &phase_start);

  //Free memory
  free_node(root);
  free(root);
  record_phase(&free_seconds, &phase_start);
}

/*
 * If a particle moves beyond any of the boundaries then bounce it back
 */
void bounce(double *x, double *y, double *u, double *v) {
  double W = 1.0f, H = 1.0f;
  if(*x > W) {
    *x = 2*W - *x;
    *u = -*u;
  }

  if(*x < 0) {
    *x = -*x;
    *u = -*u;
  }

  if(*y > H) {
    *y = 2*H - *y;
    *v = -*v;
  }

  if(*y < 0) {
    *y = -*y;
    *v = -*v;
  }
}

/*
 * Puts a particle recursively in the Barnes Hut quad-tree.
 */
void put_particle_in_tree(int new_particle, struct node_t *node) {
  //If no particle is assigned to the node
  if(!node->has_particle) {
    node->particle = new_particle;
    node->has_particle = 1;
  }
  //If the node has no children
  else if(!node->has_children) {
    // Bound pathological subdivision without changing the force approximation.
    if (node->depth >= 64) fail("tree depth limit reached (coincident or very close positions)");
    //Allocate and initiate children
    node->children = malloc(4*sizeof(struct node_t));
    if (!node->children) fail("could not allocate tree children");
    for(int i = 0; i < 4; i++) {
      set_node(&node->children[i]);
      node->children[i].depth = node->depth + 1;
    }

    //Set boundaries for the children
    node->children[0].min_x = node->min_x; node->children[0].max_x = (node->min_x + node->max_x)/2;
    node->children[0].min_y = node->min_y; node->children[0].max_y = (node->min_y + node->max_y)/2;

    node->children[1].min_x = (node->min_x + node->max_x)/2; node->children[1].max_x = node->max_x;
    node->children[1].min_y = node->min_y; node->children[1].max_y = (node->min_y + node->max_y)/2;

    node->children[2].min_x = node->min_x; node->children[2].max_x = (node->min_x + node->max_x)/2;
    node->children[2].min_y = (node->min_y + node->max_y)/2; node->children[2].max_y = node->max_y;

    node->children[3].min_x = (node->min_x + node->max_x)/2; node->children[3].max_x = node->max_x;
    node->children[3].min_y = (node->min_y + node->max_y)/2; node->children[3].max_y = node->max_y;

    //Put old particle into the appropriate child
    place_particle(node->particle, node);

    //Put new particle into the appropriate child
    place_particle(new_particle, node);

    //It now has children
    node->has_children = 1;
  }
  //Add the new particle to the appropriate children
  else {
    //Put new particle into the appropriate child
    place_particle(new_particle, node);
  }
}


/*
 * Puts a particle in the right child of a node with children.
 */
void place_particle(int particle, struct node_t *node) {
  if(x[particle] <= (node->min_x + node->max_x)/2 && y[particle] <= (node->min_y + node->max_y)/2) {
    put_particle_in_tree(particle, &node->children[0]);
  } else if(x[particle] > (node->min_x + node->max_x)/2 && y[particle] < (node->min_y + node->max_y)/2) {
    put_particle_in_tree(particle, &node->children[1]);
  } else if(x[particle] < (node->min_x + node->max_x)/2 && y[particle] > (node->min_y + node->max_y)/2) {
    put_particle_in_tree(particle, &node->children[2]);
  } else {
    put_particle_in_tree(particle, &node->children[3]);
  }
}

/*
 * Sets initial values for a new node
 */
void set_node(struct node_t *node) {
  node->has_particle = 0;
  node->has_children = 0;
}

/*
 * Frees memory for a node and its children recursively.
 */
void free_node(struct node_t *node){
  if(node->has_children){
    free_node(&node->children[0]);
    free_node(&node->children[1]);
    free_node(&node->children[2]);
    free_node(&node->children[3]);
    free(node->children);
  }
}

/*
 * Calculates the total mass for the node. It recursively updates the mass
 * of itself and all of its children.
 */
double calculate_mass(struct node_t *node) {
  if(!node->has_particle) {
    node->total_mass = 0;
  } else if(!node->has_children) {
    node->total_mass = mass[node->particle];
  } else {
    node->total_mass = 0;
    for(int i = 0; i < 4; i++) {
      node->total_mass += calculate_mass(&node->children[i]);
    }
  }
  return node->total_mass;
}

/*
 * Calculates the x-position of the centre of mass for the
 * node. It recursively updates the position of itself and
 * all of its children.
 */
double calculate_center_of_mass_x(struct node_t *node) {
  if(!node->has_children) {
    node->c_x = x[node->particle];
  } else {
    node->c_x = 0;
    double m_tot = 0;
    for(int i = 0; i < 4; i++) {
      if(node->children[i].has_particle) {
        node->c_x += node->children[i].total_mass*calculate_center_of_mass_x(&node->children[i]);
        m_tot += node->children[i].total_mass;
      }
    }
    node->c_x /= m_tot;
  }
  return node->c_x;
}

/*
 * Calculates the y-position of the centre of mass for the
 * node. It recursively updates the position of itself and
 * all of its children.
 */
double calculate_center_of_mass_y(struct node_t *node) {
  if(!node->has_children) {
    node->c_y = y[node->particle];
  } else {
    node->c_y = 0;
    double m_tot = 0;
    for(int i = 0; i < 4; i++) {
      if(node->children[i].has_particle) {
        node->c_y += node->children[i].total_mass*calculate_center_of_mass_y(&node->children[i]);
        m_tot += node->children[i].total_mass;
      }
    }
    node->c_y /= m_tot;
  }
  return node->c_y;
}

/*
 * Calculates the forces in a time step of all particles in
 * the simulation using the Barnes Hut quad tree.
 */
void update_forces(void){
  // The tree and positions are read-only; iteration i owns force_[i].
#ifdef _OPENMP
#pragma omp parallel for default(none) shared(N, force_x, force_y, root) schedule(runtime)
#endif
  for(int i = 0; i < N; i++) {
    force_x[i] = 0;
    force_y[i] = 0;
    update_forces_help(i, root);
  }
}

/*
 * Help function for calculating the forces recursively
 * using the Barnes Hut quad tree.
 */
void update_forces_help(int particle, struct node_t *node) {
  //The node is a leaf node with a particle and not the particle itself
  if(!node->has_children && node->has_particle && node->particle != particle) {
    double r = sqrt((x[particle] - node->c_x)*(x[particle] - node->c_x) + (y[particle] - node->c_y)*(y[particle] - node->c_y));
    calculate_force(particle, node, r);
  }
  //The node has children
  else if(node->has_children) {
    //Calculate r and theta
    double r = sqrt((x[particle] - node->c_x)*(x[particle] - node->c_x) + (y[particle] - node->c_y)*(y[particle] - node->c_y));
    double theta = (node->max_x - node->min_x)/r;

    /* If the distance to the node's centre of mass is far enough, calculate the force,
     * otherwise traverse further down the tree
     */
    if(theta < 0.5){
      calculate_force(particle, node, r);
    } else {
      update_forces_help(particle, &node->children[0]);
      update_forces_help(particle, &node->children[1]);
      update_forces_help(particle, &node->children[2]);
      update_forces_help(particle, &node->children[3]);
    }
  }
}

/*
 * Calculates and updates the force of a particle from a node.
 */
void calculate_force(int particle, struct node_t *node, double r){
  double temp = -grav*mass[particle]*node->total_mass/((r + epsilon)*(r + epsilon)*(r + epsilon));
  force_x[particle] += (x[particle] - node->c_x)*temp;
  force_y[particle] += (y[particle] - node->c_y)*temp;
}


int main(int argc, char **argv) {
    const char *filename = NULL, *state_file = NULL;
    int override_steps = -1;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--help") == 0) {
            puts("Usage: galaxy_[seq|omp] [--steps N] [--state FILE] [--profile] [INPUT]");
            return EXIT_SUCCESS;
        } else if (strcmp(argv[i], "--profile") == 0) {
            profile_enabled = 1;
        } else if (strcmp(argv[i], "--steps") == 0) {
            if (++i == argc) fail("missing --steps value");
            override_steps = parse_steps(argv[i]);
        } else if (strcmp(argv[i], "--state") == 0) {
            if (++i == argc) fail("missing --state filename");
            state_file = argv[i];
        } else if (argv[i][0] == '-' || filename) {
            fail("unknown option or extra input file; use --help");
        } else {
            filename = argv[i];
        }
    }
    read_case(filename);
    if (override_steps >= 0) time_steps = override_steps;
    int threads = 1;
#ifdef _OPENMP
    omp_set_dynamic(0);
    if (!getenv("OMP_SCHEDULE")) omp_set_schedule(omp_sched_guided, 64);
    // Initialize the team outside the timed simulation and report its actual size.
#pragma omp parallel default(none) shared(threads)
    {
#pragma omp single
        threads = omp_get_num_threads();
    }
#endif
    double start = wall_seconds();
    for (int step = 0; step < time_steps; ++step) time_step();
    double elapsed = wall_seconds() - start;

    double vu = 0, vv = 0, sumx = 0, sumy = 0, total_mass = 0;
    for (int i = 0; i < N; ++i) {
        sumx += mass[i] * x[i];
        sumy += mass[i] * y[i];
        vu += u[i]; vv += v[i]; total_mass += mass[i];
    }
    if (!isfinite(vu) || !isfinite(vv) || !isfinite(sumx) || !isfinite(sumy) || !isfinite(total_mass))
        fail("non-finite simulation statistics");
    // Preserve the original float conversion and five-decimal stdout format.
    printf("%.5f %.5f\n%.5f %.5f\n", (double)(float)vu, (double)(float)vv,
           (double)(float)(sumx / total_mass), (double)(float)(sumy / total_mass));
    if (state_file) write_state(state_file);
    fprintf(stderr, "METRICS n=%d steps=%d threads=%d seconds=%.9f profile=%d "
            "tree_seconds=%.9f aggregate_seconds=%.9f force_seconds=%.9f "
            "integrate_seconds=%.9f free_seconds=%.9f\n",
            N, time_steps, threads, elapsed, profile_enabled, tree_seconds,
            aggregate_seconds, force_seconds, integrate_seconds, free_seconds);
    free_case();
    return EXIT_SUCCESS;
}
