package minkowskipenalties;

import java.util.Arrays;
import java.util.List;
import java.util.Random;

/**
 * The exterior point method of paper §4.2: minimise energy + c * (sum of squared penalties) for a
 * rising sequence of stiffnesses c, each time starting from the last result. Infeasible states are
 * always permitted, so no feasible starting point is needed.
 */
public final class Solver {

	/**
	 * @param initialStiffness     c at the first stage; small values let bodies pass through each other
	 * @param growth               factor by which c rises between stages
	 * @param tolerance            the change in layout units deemed negligible. Disjointness, overlap
	 *                             and containment are solved with this much to spare, so a result
	 *                             reported as feasible satisfies them outright, not nearly.
	 * @param maxStages            limit on the number of stages
	 * @param maxIterationsPerStage limit on L-BFGS iterations within each stage
	 * @param patience             how many jiggles in a row may fail before giving up
	 * @param seed                 seed for the jiggling; the same problem and seed give the same result
	 */
	public record Settings(double initialStiffness, double growth, double tolerance, int maxStages,
			int maxIterationsPerStage, int patience, long seed) {

		public static final Settings DEFAULT = new Settings(1e-3, 10, 1e-3, 10, 500, 30, 0);

		public Settings withInitialStiffness(double c) {
			return new Settings(c, growth, tolerance, maxStages, maxIterationsPerStage, patience, seed);
		}

		public Settings withGrowth(double g) {
			return new Settings(initialStiffness, g, tolerance, maxStages, maxIterationsPerStage, patience, seed);
		}

		public Settings withTolerance(double t) {
			return new Settings(initialStiffness, growth, t, maxStages, maxIterationsPerStage, patience, seed);
		}

		public Settings withMaxStages(int n) {
			return new Settings(initialStiffness, growth, tolerance, n, maxIterationsPerStage, patience, seed);
		}

		public Settings withMaxIterationsPerStage(int n) {
			return new Settings(initialStiffness, growth, tolerance, maxStages, n, patience, seed);
		}

		public Settings withPatience(int n) {
			return new Settings(initialStiffness, growth, tolerance, maxStages, maxIterationsPerStage, n, seed);
		}

		public Settings withSeed(long s) {
			return new Settings(initialStiffness, growth, tolerance, maxStages, maxIterationsPerStage, patience, s);
		}
	}

	/**
	 * @param feasible     whether every constraint holds (equalities, i.e. tangency, to within the tolerance)
	 * @param maxViolation the largest remaining violation, in layout units
	 */
	public record Result(boolean feasible, double maxViolation, double energy, int iterations, int evaluations) {
	}

	/** Violations below this multiple of the tolerance are removed without regard to energy. */
	private static final double POLISHABLE = 100;

	private final Layout layout;
	private final Settings settings;
	private int revision = -1;
	private int stage, iteration, totalIterations, totalEvaluations;
	private double stiffness;
	private double[] stageStart;
	/** Consecutive tiny steps; one alone may only mean that the line search met a kink. */
	private int tinySteps;
	/** True in the closing stage of a run, which ignores the energies to remove small violations. */
	private boolean polishing;
	/** Best state so far while jiggling, or null before that phase. */
	private double[] best;
	private double penalty, bestPenalty, bestEnergy, bestViolation;
	private int failures;
	private Random random;
	private double[] x;
	private double energy, violation;
	private Lbfgs lbfgs;
	private boolean done;

	Solver(Layout layout, Settings settings) {
		this.layout = layout;
		this.settings = settings;
	}

	/** Runs to completion. */
	public Result run() {
		while (!step(100)) {
			// keep going
		}
		return result();
	}

	/**
	 * Performs up to the given number of iterations and writes the positions back to the bodies.
	 * Editing the layout between calls (dragging a body, adding one, changing a padding)
	 * restarts the solver from the current positions.
	 *
	 * @return true when finished
	 */
	public boolean step(int iterations) {
		if (revision != layout.revision()) {
			restart();
		}
		for (int i = 0; i < iterations && !done; i++) {
			iterateOnce();
		}
		return done;
	}

	/** Starts again from the bodies' current positions, at the initial stiffness. */
	public void restart() {
		revision = layout.revision();
		stage = 0;
		stiffness = settings.initialStiffness;
		totalIterations = 0;
		totalEvaluations = 0;
		done = false;
		best = null;
		failures = 0;
		polishing = false;
		random = new Random(settings.seed);
		beginStage();
	}

	/** The index of the current stiffness stage. */
	public int stage() {
		return stage;
	}

	public Result result() {
		double v = Math.max(0, violation - settings.tolerance);
		return new Result(v == 0, v, energy, totalIterations, totalEvaluations);
	}

	private void beginStage() {
		x = Arrays.copyOf(layout.x, layout.dof());
		stageStart = x.clone();
		iteration = 0;
		tinySteps = 0;
		double c = polishing ? 1 : stiffness, e = polishing ? 0 : 1;
		// 1/(2c) is the step which exactly resolves a single active penalty
		lbfgs = new Lbfgs((p, g) -> layout.evaluate(p, e, c, settings.tolerance, g), x, 1 / (2 * c));
		measure();
	}

	private void iterateOnce() {
		boolean moved = lbfgs.iterate();
		totalIterations++;
		iteration++;
		if (moved) {
			measure();
			if (best == null) {
				System.arraycopy(x, 0, layout.x, 0, x.length);
			}
		}
		boolean penaltiesOnly = polishing || !layout.hasEnergies();
		// removing the last sliver of overlap takes finer steps than balancing energies
		double tiny = penaltiesOnly ? 0.01 * settings.tolerance : settings.tolerance;
		tinySteps = moved && lbfgs.lastMove < tiny ? tinySteps + 1 : 0;
		boolean settled = !moved || tinySteps >= 5 || (penaltiesOnly && violation <= settings.tolerance);
		if (settled || iteration >= settings.maxIterationsPerStage) {
			endStage();
		}
	}

	/** Valid only straight after a step: the last point the line search tries is the one it accepts. */
	private void measure() {
		energy = layout.lastEnergy;
		penalty = layout.lastPenalty;
		violation = layout.lastMaxViolation;
	}

	private void endStage() {
		totalEvaluations += lbfgs.evaluations;
		stage++;
		boolean feasible = violation <= settings.tolerance;
		// Without energies the stiffness is only a scale factor, so there is nothing to ramp up.
		if (layout.hasEnergies() && !polishing) {
			double change = 0;
			for (int i = 0; i < x.length; i++) {
				change = Math.max(change, Math.abs(x[i] - stageStart[i]));
			}
			boolean converged = feasible && change < settings.tolerance;
			double limit = settings.initialStiffness * Math.pow(settings.growth, settings.maxStages - 1.5);
			if (!converged && stiffness < limit) {
				stiffness *= settings.growth;
				beginStage();
				return;
			}
			if (!feasible && violation < POLISHABLE * settings.tolerance) {
				polishing = true;
				beginStage();
				return;
			}
		}
		endRun(feasible);
	}

	/** One pass through all the stages is over: accept it, or jiggle and try again. */
	private void endRun(boolean feasible) {
		boolean first = best == null;
		if (first || feasible || penalty < bestPenalty) {
			failures = first || penalty < 0.99 * bestPenalty ? 0 : failures + 1;
			best = x.clone();
			bestPenalty = penalty;
			bestEnergy = energy;
			bestViolation = violation;
		} else {
			failures++;
		}
		System.arraycopy(best, 0, layout.x, 0, best.length);
		if (bestViolation <= settings.tolerance || failures >= settings.patience) {
			energy = bestEnergy;
			violation = bestViolation;
			done = true;
		} else {
			jiggle();
		}
	}

	/** Knocks a random half of the offending pairs out of place, harder the longer nothing helps. */
	private void jiggle() {
		List<Constraint.Violation> offenders = layout.violations(-settings.tolerance);
		if (offenders.isEmpty()) {
			done = true; // only a custom requirement is unmet, and nothing says what to move
			return;
		}
		double[] y = best.clone();
		double strength = 1 << (failures % 5);
		for (Constraint.Violation v : offenders) {
			if (random.nextBoolean()) {
				double size = strength * (v.amount() + settings.tolerance);
				v.a().jiggle(y, size, random);
				v.b().jiggle(y, size, random);
			}
		}
		if (failures % 2 == 0) {
			// soften the constraints, so that the energies can tidy up, but not so far as to start over;
			// on the other turns stay stiff, in case it is the energies that are causing the jam
			stiffness = Math.max(settings.initialStiffness, Math.min(1, stiffness));
		}
		polishing = false;
		System.arraycopy(y, 0, layout.x, 0, y.length);
		beginStage();
		// until this pays off, the best state is the one on show
		System.arraycopy(best, 0, layout.x, 0, best.length);
	}
}
