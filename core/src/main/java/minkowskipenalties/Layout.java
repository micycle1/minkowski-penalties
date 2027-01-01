package minkowskipenalties;

import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.Location;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.function.BiFunction;
import java.util.function.Function;
import java.util.random.RandomGenerator;

/**
 * A layout problem (paper §1.1): bodies, geometric constraints between them, and optional energies
 * to minimise subject to those constraints. Bodies may start anywhere, however badly tangled.
 *
 * <pre>{@code
 * Layout layout = new Layout();
 * RigidBody region = layout.add(polygon);            // fixed
 * List<Body> stones = new ArrayList<>();
 * for (Geometry g : geometries)
 *     stones.add(layout.add(g).movable().rotatable());
 * layout.contains(region, stones);
 * layout.disjoint(stones).padding(2);
 * layout.solve();
 * for (Body s : stones) draw(s.geometry());
 * }</pre>
 *
 * Not thread-safe, though evaluation itself uses several threads for large problems.
 */
public final class Layout {

	private record RegionKey(int shape, double angle, double logScale, boolean complement) {
	}

	private record PairKey(Region p, Region q) {
	}

	private static final int MAX_CACHED = 20_000;
	private static final int PARALLEL_THRESHOLD = 24;

	/** Values of the free parameters. */
	double[] x = new double[16];
	private int dof;
	/** Changes whenever the problem is edited from outside the solver. */
	private int revision;

	private final List<Body> bodies = new ArrayList<>();
	/** Edges of flexible bodies, which follow their owners. */
	private final List<Body> derived = new ArrayList<>();
	private final List<Constraint> constraints = new ArrayList<>();
	private final List<Function<Tape, Var>> energies = new ArrayList<>();
	private final List<Function<Tape, Var>> requirements = new ArrayList<>();
	private final Tape tape = new Tape();

	private final Map<Shape, Integer> shapeIds = new java.util.IdentityHashMap<>();
	private final Map<RegionKey, Region> regions = new HashMap<>();
	private final Map<PairKey, MinkowskiDifference> differences = new ConcurrentHashMap<>();

	// ---- bodies -------------------------------------------------------------------------------

	/** Adds a JTS geometry where it stands, fixed, with its centroid as pivot. */
	public RigidBody add(Geometry g) {
		Coordinate c = g.getCentroid().getCoordinate();
		return add(Shape.of(g).translated(-c.x, -c.y), c.x, c.y);
	}

	/**
	 * Adds a shape, fixed, with its local origin at (x,y). Reusing one Shape object for several bodies
	 * lets them share cached Minkowski differences.
	 */
	public RigidBody add(Shape s, double x, double y) {
		return register(new RigidBody(this, s, x, y));
	}

	/** Adds a geometry each of whose vertices the solver can move independently. */
	public FlexibleBody addFlexible(Geometry g) {
		return addFlexible(Shape.of(g));
	}

	/** Adds a shape each of whose vertices the solver can move independently. */
	public FlexibleBody addFlexible(Shape s) {
		return addFlexible(s, params(s.xy));
	}

	/**
	 * Adds a shape whose vertex coordinates x0, y0, x1, y1, ... are existing parameters. Bodies may
	 * share them, e.g. the triangles of a mesh.
	 */
	public FlexibleBody addFlexible(Shape template, Param... coordinates) {
		return register(new FlexibleBody(this, template, coordinates.clone(), null));
	}

	/**
	 * Adds a shape whose vertices are computed from arbitrary parameters.
	 *
	 * @param template supplies the topology (which vertices form which rings) and rounding radius
	 * @param init     initial parameter values
	 * @param vertices maps parameters to the template's vertices, as x0, y0, x1, y1, ...
	 */
	public FlexibleBody addParametric(Shape template, double[] init, BiFunction<Tape, Var[], Var[]> vertices) {
		return addParametric(template, params(init), vertices);
	}

	/** As above, with existing parameters, which may be shared with other bodies. */
	public FlexibleBody addParametric(Shape template, Param[] params, BiFunction<Tape, Var[], Var[]> vertices) {
		return register(new FlexibleBody(this, template, params.clone(), vertices));
	}

	private Param[] params(double[] init) {
		return Arrays.stream(init).mapToObj(this::param).toArray(Param[]::new);
	}

	void registerDerived(Body b) {
		derived.add(b);
		touch();
	}

	private <T extends Body> T register(T b) {
		bodies.add(b);
		touch();
		return b;
	}

	/** Takes a body out of the layout, along with its part in every constraint. */
	public void remove(Body b) {
		List<Body> gone = new ArrayList<>(List.of(b));
		if (b instanceof FlexibleBody f) {
			gone.addAll(f.edgesIfAny());
		}
		bodies.removeAll(gone);
		derived.removeAll(gone);
		for (Constraint c : constraints) {
			c.as.removeAll(gone);
			c.bs.removeAll(gone);
		}
		touch();
	}

	public List<Body> bodies() {
		return Collections.unmodifiableList(bodies);
	}

	/** An extra degree of freedom for use in {@link #minimize} or {@link #require}. */
	public Param param(double init) {
		return param(init, 1);
	}

	Param param(double init, double unit) {
		if (dof == x.length) {
			x = Arrays.copyOf(x, 2 * dof);
		}
		Param p = new Param(this, dof++, unit, 0);
		p.set(init);
		return p;
	}

	Param constant(double v) {
		return new Param(this, -1, 1, v);
	}

	// ---- constraints --------------------------------------------------------------------------

	/** No two of these bodies may overlap. */
	public Constraint disjoint(Collection<? extends Body> all) {
		return register(new Constraint(this, Constraint.Type.DISJOINT, all, null));
	}

	/** No body of one group may overlap any of the other. */
	public Constraint disjoint(Collection<? extends Body> as, Collection<? extends Body> bs) {
		return register(new Constraint(this, Constraint.Type.DISJOINT, as, bs));
	}

	public Constraint disjoint(Body a, Body b) {
		return disjoint(List.of(a), List.of(b));
	}

	/** The two bodies must overlap (or at least touch). */
	public Constraint overlap(Body a, Body b) {
		return register(new Constraint(this, Constraint.Type.OVERLAP, List.of(a), List.of(b)));
	}

	/** The two bodies must touch without overlapping. */
	public Constraint tangent(Body a, Body b) {
		return register(new Constraint(this, Constraint.Type.TANGENT, List.of(a), List.of(b)));
	}

	/** Every one of these bodies must lie within the container. */
	public Constraint contains(Body container, Collection<? extends Body> contents) {
		return register(new Constraint(this, Constraint.Type.CONTAINS, List.of(container), contents));
	}

	public Constraint contains(Body container, Body content) {
		return contains(container, List.of(content));
	}

	/** The content must lie within the container and touch its boundary from inside. */
	public Constraint inscribed(Body container, Body content) {
		return register(new Constraint(this, Constraint.Type.INSCRIBED, List.of(container), List.of(content)));
	}

	private Constraint register(Constraint c) {
		constraints.add(c);
		touch();
		return c;
	}

	public void remove(Constraint c) {
		constraints.remove(c);
		touch();
	}

	/** Adds an energy to minimise, once the constraints allow. See {@link Energies}. */
	public Layout minimize(Function<Tape, Var> energy) {
		energies.add(energy);
		touch();
		return this;
	}

	/** Adds a custom constraint: the function must be made zero or negative. */
	public Layout require(Function<Tape, Var> violation) {
		requirements.add(violation);
		touch();
		return this;
	}

	// ---- solving ------------------------------------------------------------------------------

	/** Solves with default settings. The bodies are left in their final positions. */
	public Solver.Result solve() {
		return solver().run();
	}

	/** A solver which can be stepped, e.g. a few iterations per animation frame. */
	public Solver solver() {
		return new Solver(this, Solver.Settings.DEFAULT);
	}

	public Solver solver(Solver.Settings settings) {
		return new Solver(this, settings);
	}

	/** All pairs which currently violate a constraint by more than the tolerance. */
	public List<Constraint.Violation> violations(double tolerance) {
		List<Constraint.Violation> out = new ArrayList<>();
		update(x);
		// a negative tolerance asks for near misses too
		double slack = Math.max(0, -tolerance);
		List<Body[]> pairs = new ArrayList<>();
		for (Constraint c : constraints) {
			pairs.clear();
			c.candidates(pairs, slack);
			for (Constraint.Term t : terms(c, pairs, slack)) {
				if (t != null && t.amount() > tolerance) {
					out.add(new Constraint.Violation(c, t.a(), t.b(), t.amount()));
				}
			}
		}
		return out;
	}

	/** Puts each body at a random point of the region, at a random angle if it can rotate. */
	public void scatter(Collection<? extends RigidBody> bodies, Geometry region, RandomGenerator rng) {
		Envelope e = region.getEnvelopeInternal();
		if (!(region.getArea() > 0)) {
			throw new IllegalArgumentException("scatter needs a region with some area");
		}
		IndexedPointInAreaLocator in = new IndexedPointInAreaLocator(region);
		for (RigidBody b : bodies) {
			Coordinate c = new Coordinate();
			do {
				c.x = e.getMinX() + rng.nextDouble() * e.getWidth();
				c.y = e.getMinY() + rng.nextDouble() * e.getHeight();
			} while (in.locate(c) == Location.EXTERIOR);
			b.at(c.x, c.y);
			if (b.angle().isFree()) {
				b.rotated(rng.nextDouble() * 2 * Math.PI);
			}
		}
	}

	// ---- evaluation ---------------------------------------------------------------------------

	int dof() {
		return dof;
	}

	int revision() {
		return revision;
	}

	/** Tells any running solver that the problem has changed under it. */
	void touch() {
		revision++;
	}

	boolean hasEnergies() {
		return !energies.isEmpty();
	}

	private void update(double[] at) {
		for (Body b : bodies) {
			b.update(at);
		}
		for (Body b : derived) {
			b.update(at);
		}
	}

	private Constraint.Term[] terms(Constraint c, List<Body[]> pairs, double slack) {
		Constraint.Term[] out = new Constraint.Term[pairs.size()];
		if (c.type == Constraint.Type.CONTAINS || c.type == Constraint.Type.INSCRIBED) {
			for (Body a : c.as) {
				if (!a.isDisk()) {
					a.complementRegion(); // build before going parallel
				}
			}
		}
		if (differences.size() > MAX_CACHED) {
			differences.clear();
		}
		if (pairs.size() >= PARALLEL_THRESHOLD) {
			Arrays.parallelSetAll(out, i -> term(c, pairs.get(i), slack));
		} else {
			Arrays.setAll(out, i -> term(c, pairs.get(i), slack));
		}
		return out;
	}

	private Constraint.Term term(Constraint c, Body[] ab, double slack) {
		boolean keep = ab[0].shapeIsConstant() && ab[1].shapeIsConstant();
		return c.evaluate(ab[0], ab[1], slack, keep ? this::cachedDifference : MinkowskiDifference::new);
	}

	private MinkowskiDifference cachedDifference(Region p, Region q) {
		return differences.computeIfAbsent(new PairKey(p, q), k -> new MinkowskiDifference(k.p, k.q));
	}

	Region sharedRegion(Shape s, double angle, double logScale, boolean complement, BiFunction<Shape, Boolean, Region> build) {
		if (regions.size() > MAX_CACHED) {
			regions.clear();
		}
		int id = shapeIds.computeIfAbsent(s, k -> shapeIds.size());
		return regions.computeIfAbsent(new RegionKey(id, angle, logScale, complement), k -> build.apply(s, complement));
	}

	/** Split of the last evaluation into its parts. */
	double lastEnergy, lastPenalty, lastMaxViolation;

	/**
	 * The unconstrained objective of paper Equation 2: sum of energies + stiffness * sum of squared
	 * penalties.
	 */
	double evaluate(double[] at, double stiffness, double slack, double[] grad) {
		return evaluate(at, 1, stiffness, slack, grad);
	}

	double evaluate(double[] at, double energyWeight, double stiffness, double slack, double[] grad) {
		Arrays.fill(grad, 0);
		double energy = 0, penalty = 0, worst = 0;
		for (Function<Tape, Var> e : energies) {
			Var v = e.apply(tape.reset(at));
			energy += v.v;
			tape.seed(v, energyWeight);
			tape.backward(grad);
		}
		for (Function<Tape, Var> r : requirements) {
			Var v = r.apply(tape.reset(at));
			if (v.v > 0) {
				penalty += v.v * v.v;
				worst = Math.max(worst, v.v);
				tape.seed(v, 2 * stiffness * v.v);
				tape.backward(grad);
			}
		}
		update(at);
		if (!Double.isFinite(energy + penalty) || !bodies.stream().allMatch(Body::isSane)) {
			// The line search has overreached, e.g. to a scale of exp(1000). It will back off.
			return Double.POSITIVE_INFINITY;
		}
		List<Body[]> pairs = new ArrayList<>();
		for (Constraint c : constraints) {
			pairs.clear();
			c.candidates(pairs, slack);
			for (Constraint.Term t : terms(c, pairs, slack)) {
				if (t != null) {
					double w = c.weight(), v = t.penalty();
					penalty += w * v * v;
					worst = Math.max(worst, t.amount());
					Constraint.accumulate(t, 2 * stiffness * w * v, at, grad);
				}
			}
		}
		for (Body b : bodies) {
			b.flush(grad);
		}
		lastEnergy = energy;
		lastPenalty = penalty;
		lastMaxViolation = worst;
		return energyWeight * energy + stiffness * penalty;
	}
}
