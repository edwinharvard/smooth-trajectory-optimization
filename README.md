# Smooth Trajectory Optimization

**Minimum-jerk trajectories in MATLAB using quadratic programming, with a comparison of adaptive and uniform constraint sampling.**

A trajectory can satisfy position, velocity, or acceleration bounds at sampled times and still violate them between samples. This project investigates how to enforce these continuous-time bounds efficiently: add constraints at the worst violations, or repeatedly refine a uniform grid?

Developed by **Edwin Ryerson** for **Harvard AM 205: Scientific Computing**, December 2026.

## Problem formulation

The trajectory passes through prescribed waypoints in the plane. Each segment has unit duration and uses a quintic polynomial for each coordinate, giving 12 decision variables per segment.

The objective minimizes integrated squared jerk:

$$
J = \sum_{k=1}^{s} \int_0^1
\left[\left(x_k'''(\tau)\right)^2 + \left(y_k'''(\tau)\right)^2\right]\,d\tau.
$$

Because jerk is linear in the polynomial coefficients, this becomes a convex quadratic program:

$$
\min_c \frac{1}{2}c^T Hc
\qquad\text{subject to}\qquad
A_{\mathrm{eq}}c=b_{\mathrm{eq}},\quad Ac\le b.
$$

Equality constraints enforce the waypoints, continuous velocity and acceleration across segment boundaries, and zero initial and final velocity. Endpoint accelerations remain free. The resulting trajectory is $C^2$; continuity of higher derivatives is not imposed.

Inequality rules bound an individual coordinate of position, velocity, or acceleration over a specified local-time interval. Sampling these rules produces the finite inequality system used by the solver.

## Constraint refinement

Both methods begin with one sample at the midpoint of each constraint interval. After each QP solve, the trajectory is checked over every constrained interval by evaluating its endpoints and interior stationary points, found using polynomial derivatives and roots.

| Method | Refinement after a failed feasibility check |
| --- | --- |
| **Adaptive** | Add one constraint at the point with the largest violation across all rules. |
| **Uniform** | Add interval endpoints on the first refinement, then repeatedly halve the grid spacing for every rule. |

Both methods retain previously enforced samples and stop when the maximum violation is at or below the requested tolerance. The default solver is MATLAB's `quadprog` with the `active-set` algorithm. Its initial guess follows each straight waypoint-to-waypoint segment with a rest-to-rest quintic time profile; subsequent solves use the previous solution as the starting point.

The comparison focuses on the cost of refining constraints: runtime, number of QP solves, number of sampled inequalities, final feasibility error, and objective value.

## Results from the paper

For a five-segment corridor problem with corridor half-width $w=0.05$, tighter feasibility tolerances increased the uniform method's constraint count substantially:

| Feasibility tolerance | Adaptive constraints | Uniform constraints | Adaptive time (s) | Uniform time (s) |
| --- | ---: | ---: | ---: | ---: |
| $10^{-3}$ | 30 | 340 | 0.006 | 0.012 |
| $10^{-4}$ | 35 | 660 | 0.009 | 0.032 |
| $10^{-5}$ | 35 | 2,580 | 0.009 | 0.444 |
| $10^{-6}$ | 38 | 10,260 | 0.011 | 7.789 |

These are the results reported in Table 4 of the project paper, using medians of 10 runs after one warm-up run and excluding matrix assembly. Every run reached its requested tolerance. At $10^{-6}$, adaptive refinement used approximately **270 times fewer sampled inequalities**, although it required more QP solves: 19 versus 10.

Adaptive refinement is not uniformly better. In the paper's single-segment acceleration example with component bounds of $\pm4.99$, uniform refinement reached the target tolerance in two QP solves versus five for adaptive refinement. Its first refinement imposed several useful endpoint constraints at once.

These experiments demonstrate a tradeoff between the number of solves and the size of each QP; they are not a general performance guarantee.

## Requirements

- MATLAB
- Optimization Toolbox, for `quadprog` and `optimoptions`

## Getting started

Clone or download the repository, then set MATLAB's current folder to the directory containing the `.m` files:

```bash
git clone https://github.com/edwinharvard/smooth-trajectory-optimization.git
cd smooth-trajectory-optimization
```

The filenames and function calls below follow the implementation included in the paper's code appendix.

To run the corridor example and plot the equality-only and constrained trajectories:

```matlab
scenario2d
```

To compare adaptive and uniform refinement across feasibility tolerances:

```matlab
tolerance
```

### Call the solver directly

The solver in the appendix is named `temp.m`. This example compares both methods for a single segment with acceleration bounds on both coordinates:

```matlab
waypoints = [0, 0; 1, 1];
B = 4.99;
goal = 1e-3;
maxIterations = 200;

limits = struct( ...
    'segment', {1, 1, 1, 1}, ...
    'type', 'acceleration', ...
    'bound', {-B, B, -B, B}, ...
    'sense', {'lower', 'upper', 'lower', 'upper'}, ...
    'interval', [0, 1], ...
    'axis', {'x', 'x', 'y', 'y'});

[cAdaptive, adaptive] = temp( ...
    waypoints, limits, goal, maxIterations, 'adaptive');
[cUniform, uniform] = temp( ...
    waypoints, limits, goal, maxIterations, 'uniform');

disp(adaptive.message)
disp(uniform.message)
```

Check `result.success` before treating either returned trajectory as satisfying the requested tolerance. The result structure also includes `maxViolation`, `iterations`, `elapsedTime`, `fval`, and the QP matrices. For example, `size(adaptive.A, 1)` gives the final number of sampled inequalities.

Each segment's coefficients are stored as six coefficients for the x-coordinate followed by six for the y-coordinate, in ascending powers of local time $\tau\in[0,1]$.

### Define custom constraints

Each entry in `limits` specifies one rule:

| Field | Meaning |
| --- | --- |
| `segment` | Segment index, starting at 1 |
| `type` | `'position'`, `'velocity'`, or `'acceleration'` |
| `bound` | Scalar upper or lower bound |
| `sense` | `'upper'` or `'lower'` |
| `interval` | Local-time interval `[t0, t1]` within `[0, 1]` |
| `axis` | `'x'` or `'y'` |

The paper's scenarios examine one constraint type at a time so feasibility errors have a consistent scale. If mixing position, velocity, and acceleration rules, account for their different units when interpreting a single absolute tolerance.

## Scope

This is a numerical study of fixed-waypoint, fixed-duration polynomial trajectories. It does not optimize segment durations or model a robot's full dynamics. Velocity and acceleration bounds apply to coordinate components rather than vector magnitudes. Feasibility checks use floating-point polynomial root calculations and a prescribed tolerance.

## Project paper

Edwin Ryerson. *Smooth Trajectory Optimization Using Quadratic Programming: A Comparison of Adaptive and Uniform Constraint Sampling.* Harvard University, AM 205 Final Project, December 8, 2026.

The paper contains the mathematical derivation, experiments, basis-conditioning comparison, references, and implementation appendix.
