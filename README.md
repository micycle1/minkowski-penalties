# Minkowski penalties for Java

Say which shapes must be disjoint, nested or touching, start them anywhere, and a solver moves them until
it is so. This is a Java 17 version of [Minkowski Penalties: Robust Differentiable Constraint Enforcement
for Vector Graphics](https://minarcik.com/minkowski-penalties/) (Minarčík, Estep, Ni and Crane, SIGGRAPH 2024).
Shapes go in and come out as [JTS](https://github.com/locationtech/jts) geometries, and JTS is the only dependency.

![The paper's Figure 1, redone](docs/siggraph.png)

That is `examples/Siggraph.java`: seven letters, seven separate problems, and between the I and the G the
tangle from which the G started.

## Build and run

```bash
mvn package
```

```bash
java -cp "examples/target/*:examples/target/lib/*" minkowskipenalties.examples.Playground
```

On Windows, use `;` instead of `:`. `Playground` is a window: draw a line and it becomes a body, drag bodies to
shove the others aside, press up and down to change the gap, and backspace to delete the newest. `Siggraph` and
`Gallery` write PNGs to `output/`. `Gallery` takes names (`tangent overfull squares fonts cell seeds flatten`)
if you don't want them all. The library alone is `core/target/minkowski-penalties-0.1.0.jar`.

## Use

```java
Geometry region = Shape.circle(100).toGeometry();   // or any JTS polygon, holes included
Geometry star = Shape.polygon(0, -14, 4, -4, 14, 0, 4, 4, 0, 14, -4, 4, -14, 0, -4, -4).toGeometry();

Layout layout = new Layout();
RigidBody dish = layout.add(region);                // fixed unless told otherwise
List<RigidBody> stars = new ArrayList<>();
for (int i = 0; i < 40; i++) {
    stars.add(layout.add(star).movable().rotatable());
}
layout.scatter(stars, region, new Random(1));       // overlapping is fine
layout.disjoint(stars).padding(2);
layout.contains(dish, stars).padding(2);

Solver.Result result = layout.solve();
System.out.println(result.feasible() + ", worst violation " + result.maxViolation());
for (RigidBody s : stars) {
    Geometry placed = s.geometry();                 // or s.transform(), a JTS AffineTransformation
}
```

There are also `overlap`, `tangent` and `inscribed`. `scalable()` frees the size. `minimize` adds an objective and
`require` a home-made constraint. Both are written with a small autodiff type, `Var`:

```java
layout.minimize(t -> t.get(stars.get(0).x()).square().mul(0.01));  // pull one star towards x = 0
```

`Energies` has the paper's objectives ready-made: bending, graph layout, stochastic neighbour embedding, mesh
flattening and so on. `addFlexible` frees every vertex of a shape, and `addParametric` lets you compute the vertices
from whatever parameters you like.

### For one pair of geometries

```java
Geometry a = Shape.rectangle(10, 10).toGeometry(), b = Shape.circle(3).toGeometry();
double depth = Minkowski.penetrationDepth(a, b);    // negative if they overlap
Vector2D push = Minkowski.separate(a, b);           // shortest move that takes b out of a
Vector2D pull = Minkowski.moveInside(a, b);
Geometry sum = Minkowski.sum(a, b);                 // also difference, innerFit
```

### In a sketch

Don't call `solve()`. Call `step` once a frame and draw whatever state it has reached:

```java
Constraint gap = layout.disjoint(stars);
Solver solver = layout.solver();
for (int frame = 0; frame < 60; frame++) {          // your draw loop
    gap.padding(3 + 2 * Math.sin(frame * 0.05));    // animate anything
    stars.get(0).pinned(true).at(frame, 0);         // hold one body and move it by hand
    solver.step(5);
}
```

Editing the layout restarts the solver from the current positions, so all of this is safe mid-run. Restarting is
cheap. `examples/processing/MinkowskiSketch` does it with 120 shapes fleeing the mouse: 1.7 ms a frame in the
solver on average and 7.7 ms at worst, on a 4-core cloud machine.

![Processing sketch](docs/processing.png)

- If the layout has energies, the starting stiffness decides the character of the motion. Low (the default, 1e-3) lets
  shapes slide through one another and find room. High (1 or more) makes them shove, which better preserves their
  order: `layout.solver(Solver.Settings.DEFAULT.withInitialStiffness(1))`. With constraints alone it changes nothing.
- Use `Glyphs.text` for lettering, not JTS's `FontGlyphReader`. With OpenType/CFF fonts the latter fills in the holes
  of letters as extra polygons, which are invalid. `Shape.of` rejects them.
- `Shape.circle`, `capsule`, `roundedRectangle` and `rounded(r)` are exact, and quicker than a polygon with many sides.
  (As a container, a rounded shape other than a circle is turned into a polygon.)
- Reuse one `Shape` for identical bodies. If they only translate, they share cached work.
- Infeasible is not useless: overfilled regions settle into an evenly squashed heap. From left to right, 80, 130, 190
  and 260 letters; only the first fits.

![Overfull](docs/overfull.png)

Curves and membranes can be bodies too. The cell's wall is a flexible polygon containing the rest:

![Cell](docs/cell.png)

More pictures: [tangency](docs/tangent.png), [fonts arranged by similarity](docs/fonts.png),
[a mesh flattened from random positions](docs/flatten.png).

## How it works, and where it departs from the paper

As in the paper, shapes A and B overlap when the origin is inside the Minkowski difference A − B, and the distance φ from
the origin to that set's boundary says by how much. Disjoint costs max(0, −φ), overlapping max(0, φ), touching |φ|, and
containment is disjointness from the container's complement. Padding shifts φ. The solver minimises
energy + c·Σ cost², raising c tenfold from 1e-3, with L-BFGS and a Lewis–Overton line search. Gradients come from the
one or two vertex/edge pairs that determine φ.

What I did differently:

- **φ without building A − B.** The candidate boundary segments (the reduced convolution of Behar and Lien) are
  visited in order of distance from the origin, and split where they cross only when reached. It stops at the first
  that is really on the boundary.
- **Shapes that cannot fit.** If no translation puts the content in its container, φ is −∞ and the paper offers nothing to
  descend. Here the cost becomes the greatest protrusion, so shapes can turn, shrink or bend until they fit.
- **Jiggling.** If the paper's method ends infeasible, the bodies involved are nudged at random and the solver tries
  again. Of eight random starts for a letter-packing test, the paper's method alone solved two and jiggling all eight.
  `withPatience(0)` turns it off.
- **Strictness.** The solver aims one tolerance (1e-3) past each inequality, and finishes with a short pass that ignores
  the energies if tiny violations remain. "Feasible" therefore means no overlap at all, not nearly none. The price
  is a slightly higher energy. Tangency holds to within the tolerance.
- **No energies, no slow start.** With only constraints to meet, the ramp in c does nothing useful, and is skipped.
- **Two formulas in the supplement** look misprinted, so I used the standard ones: the bending energy lacks a division
  by edge length, and the bounding-box formula in A.2 does not halve the extents.
- **Sort-and-sweep** finds nearby pairs, where the paper suggests a spatial hash.

## What was checked

`mvn package` runs 31 tests. φ agrees with JTS to 1e-6 on 4,000 random pairs, and containment on 3,000, against
Minkowski sums built the slow way by triangulation and union. Gradients agree with finite differences, and JTS judges
the finished packings.

Timings for Figure 1 on a 4-core cloud machine: 0.13 s (P) to 2.05 s (S), 6.2 s for all seven. The paper reports 4 to 74 s
on an M1 Max, but for different scenes, so that is not a race result. Packing 17 unit squares into the smallest square
gives a side of 4.7073 as the best of 200 starts; the paper gets 4.75 and the best known is 4.6756.

## Limits

- Dense packings are hard. Filling a G with bars took up to about 3 s at 57% full or less. Between 65% and 79%,
  three cases of five succeeded, in 2 to 29 s, and the other two never did. This is a local method, not a nesting engine.
- A failure proves nothing: `feasible == false` means it gave up.
- `Energies.embedding` and `repulsion` compare every pair of bodies, so they slow down with the square of the number.
- Flexible containers cannot have a rounding radius (it throws). Give their contents padding instead.
- A flexible polygon can cross itself, after which its "inside" means little. Bending energy discourages that; nothing
  forbids it. For open curves, constrain `edges()` to keep a curve off its neighbours segment by segment.
- `Layout` and `Solver` are not thread-safe. The solver does use several threads itself.
