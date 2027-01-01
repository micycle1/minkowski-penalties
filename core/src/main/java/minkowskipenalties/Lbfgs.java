package minkowskipenalties;

/**
 * L-BFGS (Liu and Nocedal 1989) with the bisection line search of Lewis and Overton (2009), whose
 * weak Wolfe conditions suit objectives that are only piecewise smooth.
 */
final class Lbfgs {

	interface Function {
		double eval(double[] x, double[] grad);
	}

	private static final int MEMORY = 12;
	private static final double C1 = 1e-4, C2 = 0.9;
	private static final int MAX_BISECTIONS = 40;

	private final Function f;
	private final int n;
	private final double[] x, g, d, xt, gt;
	private final double[][] s = new double[MEMORY][], y = new double[MEMORY][];
	private final double[] rho = new double[MEMORY], alpha = new double[MEMORY];
	private int stored, head;
	private double fx;
	/** Step length per unit gradient to try before there is any curvature information. */
	private final double firstStep;
	/** Largest change in any coordinate at the last iteration. */
	double lastMove;
	int evaluations;

	Lbfgs(Function f, double[] x, double firstStep) {
		this.f = f;
		this.x = x;
		this.firstStep = firstStep;
		n = x.length;
		g = new double[n];
		d = new double[n];
		xt = new double[n];
		gt = new double[n];
		fx = f.eval(x, g);
		evaluations = 1;
	}

	double value() {
		return fx;
	}

	double gradientNorm() {
		double m = 0;
		for (double v : g) {
			m = Math.max(m, Math.abs(v));
		}
		return m;
	}

	/** One iteration, updating x in place. Returns false if no descent could be found. */
	boolean iterate() {
		if (gradientNorm() == 0) {
			return false;
		}
		if (attempt()) {
			return true;
		}
		if (stored == 0) {
			return false;
		}
		stored = 0; // stale curvature: fall back to steepest descent
		return attempt();
	}

	private boolean attempt() {
		direction();
		double slope = dot(g, d);
		if (!(slope < 0)) {
			return false;
		}
		double lo = 0, hi = Double.POSITIVE_INFINITY, t = 1, ft = 0;
		boolean ok = false;
		for (int i = 0; i < MAX_BISECTIONS; i++) {
			for (int k = 0; k < n; k++) {
				xt[k] = x[k] + t * d[k];
			}
			ft = f.eval(xt, gt);
			evaluations++;
			if (!(ft <= fx + C1 * t * slope)) {
				hi = t;
			} else {
				ok = true;
				if (dot(gt, d) >= C2 * slope) {
					break;
				}
				lo = t;
			}
			if (hi < Double.POSITIVE_INFINITY && lo > 0 && hi - lo < 1e-3 * hi) {
				// Pinned against a kink: accept the good end of the bracket.
				t = lo;
				for (int k = 0; k < n; k++) {
					xt[k] = x[k] + t * d[k];
				}
				ft = f.eval(xt, gt);
				evaluations++;
				break;
			}
			ok = false;
			t = hi < Double.POSITIVE_INFINITY ? 0.5 * (lo + hi) : 2 * t;
		}
		if (!ok && !(ft < fx)) {
			return false;
		}
		int slot = head;
		if (s[slot] == null) {
			s[slot] = new double[n];
			y[slot] = new double[n];
		}
		double sy = 0, yy = 0;
		lastMove = 0;
		for (int k = 0; k < n; k++) {
			double a = xt[k] - x[k], b = gt[k] - g[k];
			s[slot][k] = a;
			y[slot][k] = b;
			sy += a * b;
			yy += b * b;
			lastMove = Math.max(lastMove, Math.abs(a));
		}
		if (sy > 1e-14 * yy) {
			rho[slot] = 1 / sy;
			head = (head + 1) % MEMORY;
			stored = Math.min(stored + 1, MEMORY);
		}
		System.arraycopy(xt, 0, x, 0, n);
		System.arraycopy(gt, 0, g, 0, n);
		fx = ft;
		return true;
	}

	/** Two-loop recursion. */
	private void direction() {
		for (int k = 0; k < n; k++) {
			d[k] = -g[k];
		}
		if (stored == 0) {
			for (int k = 0; k < n; k++) {
				d[k] *= firstStep;
			}
			return;
		}
		for (int i = 0; i < stored; i++) {
			int j = Math.floorMod(head - 1 - i, MEMORY);
			alpha[j] = rho[j] * dot(s[j], d);
			for (int k = 0; k < n; k++) {
				d[k] -= alpha[j] * y[j][k];
			}
		}
		int last = Math.floorMod(head - 1, MEMORY);
		double gamma = 1 / (rho[last] * dot(y[last], y[last]));
		for (int k = 0; k < n; k++) {
			d[k] *= gamma;
		}
		for (int i = stored - 1; i >= 0; i--) {
			int j = Math.floorMod(head - 1 - i, MEMORY);
			double b = rho[j] * dot(y[j], d);
			for (int k = 0; k < n; k++) {
				d[k] += (alpha[j] - b) * s[j][k];
			}
		}
	}

	private static double dot(double[] a, double[] b) {
		double t = 0;
		for (int i = 0; i < a.length; i++) {
			t += a[i] * b[i];
		}
		return t;
	}
}
