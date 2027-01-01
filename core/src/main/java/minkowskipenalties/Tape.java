package minkowskipenalties;

import java.util.Arrays;

/**
 * A small reverse-mode automatic differentiator for scalar code. Objectives and custom shape
 * parameterisations are written as ordinary Java over {@link Var}s; the penalties supply their own
 * derivatives and do not pass through here.
 *
 * <pre>{@code
 * layout.minimize(t -> {
 *     Var dx = t.get(a.x()).sub(t.get(b.x()));
 *     Var dy = t.get(a.y()).sub(t.get(b.y()));
 *     return dx.square().add(dy.square());
 * });
 * }</pre>
 */
public final class Tape {

	private int n;
	private int[] pa = new int[256], pb = new int[256];
	private double[] da = new double[256], db = new double[256];
	private double[] adj = new double[256];
	private Param[] leaf = new Param[256];
	private double[] x;

	Tape reset(double[] x) {
		Arrays.fill(leaf, 0, n, null);
		n = 0;
		this.x = x;
		return this;
	}

	/** The current value of a layout parameter, as a differentiable number. */
	public Var get(Param p) {
		Var v = push(p.at(x), -1, 0, -1, 0);
		if (p.isFree()) {
			leaf[v.id] = p;
		}
		return v;
	}

	public Var constant(double c) {
		return push(c, -1, 0, -1, 0);
	}

	public Var sum(Var... vars) {
		Var s = constant(0);
		for (Var v : vars) {
			s = s.add(v);
		}
		return s;
	}

	/** Euclidean length of (x,y). */
	public Var hypot(Var x, Var y) {
		return x.square().add(y.square()).sqrt();
	}

	/** Any function of one variable whose value and derivative you already know. */
	public Var custom(Var a, double value, double derivative) {
		return op(value, a, derivative);
	}

	/** Any function of two variables whose value and partial derivatives you already know. */
	public Var custom(Var a, Var b, double value, double da, double db) {
		return op(value, a, da, b, db);
	}

	Var op(double v, Var a, double da) {
		return push(v, a.id, da, -1, 0);
	}

	Var op(double v, Var a, double da, Var b, double db) {
		if (a.tape != this || b.tape != this) {
			throw new IllegalArgumentException("a Var was kept from an earlier evaluation");
		}
		return push(v, a.id, da, b.id, db);
	}

	private Var push(double v, int a, double wa, int b, double wb) {
		if (n == pa.length) {
			int c = 2 * n;
			pa = Arrays.copyOf(pa, c);
			pb = Arrays.copyOf(pb, c);
			da = Arrays.copyOf(da, c);
			db = Arrays.copyOf(db, c);
			adj = Arrays.copyOf(adj, c);
			leaf = Arrays.copyOf(leaf, c);
		}
		pa[n] = a;
		pb[n] = b;
		da[n] = wa;
		db[n] = wb;
		adj[n] = 0;
		return new Var(this, n++, v);
	}

	void seed(Var v, double w) {
		adj[v.id] += w;
	}

	/** Propagates all seeds back to the parameters. */
	void backward(double[] grad) {
		for (int i = n - 1; i >= 0; i--) {
			double g = adj[i];
			if (g == 0) {
				continue;
			}
			if (leaf[i] != null) {
				leaf[i].addGradient(g, grad);
			}
			if (pa[i] >= 0) {
				adj[pa[i]] += g * da[i];
			}
			if (pb[i] >= 0) {
				adj[pb[i]] += g * db[i];
			}
			adj[i] = 0;
		}
	}
}
