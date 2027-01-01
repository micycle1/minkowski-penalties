package minkowskipenalties;

import java.util.List;
import java.util.function.Function;

/**
 * Ready-made objectives from the paper's supplement (Appendix C), for {@link Layout#minimize}. Those
 * documented as "zero when" can equally be given to {@link Layout#require}.
 */
public final class Energies {

	private Energies() {
	}

	/** Several energies as one weighted by w. */
	public static Function<Tape, Var> scaled(double w, Function<Tape, Var> e) {
		return t -> e.apply(t).mul(w);
	}

	/**
	 * Bending energy of a polyline: the integral of squared curvature (C.1). The turn at each vertex
	 * is measured as 2 sin(theta/2) and spread over half of each adjoining edge.
	 */
	public static Function<Tape, Var> bending(FlexibleBody curve) {
		return t -> {
			int n = curve.vertexCount();
			Var[] x = xs(t, curve), y = ys(t, curve);
			Var e = t.constant(0), dx0 = null, dy0 = null, l0 = null;
			for (int i = 0; i + 1 < n; i++) {
				Var dx = x[i + 1].sub(x[i]), dy = y[i + 1].sub(y[i]), l = t.hypot(dx, dy).add(1e-9);
				if (i > 0) {
					// (2 sin(theta/2))^2 = 2 (1 - cos theta)
					Var cos = dx.mul(dx0).add(dy.mul(dy0)).div(l.mul(l0));
					e = e.add(cos.neg().add(1).mul(4).div(l.add(l0)));
				}
				dx0 = dx;
				dy0 = dy;
				l0 = l;
			}
			return e;
		};
	}

	/** Zero when all edges of a polyline are equally long: the sum of squared deviations (C.1). */
	public static Function<Tape, Var> evenSpacing(FlexibleBody curve) {
		return t -> {
			Var[] l = lengths(t, curve);
			Var mean = t.sum(l).div(l.length);
			Var e = t.constant(0);
			for (Var v : l) {
				e = e.add(v.sub(mean).square());
			}
			return e;
		};
	}

	/** Zero when a polyline has the given length (C.1). */
	public static Function<Tape, Var> length(FlexibleBody curve, double target) {
		return t -> t.sum(lengths(t, curve)).sub(target).square();
	}

	/** Zero when a triangle or polygon encloses at least the given area. */
	public static Function<Tape, Var> minArea(FlexibleBody polygon, double target) {
		return t -> area(t, polygon).neg().add(target).max(0);
	}

	/** Minus the square root of a polygon's area: pushes it to grow, at a rate independent of size. */
	public static Function<Tape, Var> grow(FlexibleBody polygon) {
		return t -> {
			Var a = area(t, polygon);
			// signed area, so that an inverted polygon is first turned the right way out
			return a.v > 1e-6 ? a.sqrt().neg() : a.mul(-1e-3);
		};
	}

	/** Zero when a polygon is equilateral. */
	public static Function<Tape, Var> equilateral(FlexibleBody polygon) {
		return t -> {
			int n = polygon.vertexCount();
			Var[] x = xs(t, polygon), y = ys(t, polygon), l = new Var[n];
			for (int i = 0; i < n; i++) {
				int j = (i + 1) % n;
				l[i] = t.hypot(x[j].sub(x[i]), y[j].sub(y[i]));
			}
			Var mean = t.sum(l).div(n), e = t.constant(0);
			for (Var v : l) {
				e = e.add(v.sub(mean).square());
			}
			return e;
		};
	}

	/** Sum of squared lengths of graph edges (C.2). Needs {@link #spread} to stop it collapsing. */
	public static Function<Tape, Var> spectral(List<RigidBody> nodes, int[][] edges) {
		return t -> {
			Var e = t.constant(0);
			for (int[] ij : edges) {
				RigidBody a = nodes.get(ij[0]), b = nodes.get(ij[1]);
				e = e.add(t.get(a.x()).sub(t.get(b.x())).square()).add(t.get(a.y()).sub(t.get(b.y())).square());
			}
			return e;
		};
	}

	/**
	 * Zero when points are centred on (cx,cy) with the given root-mean-square distance from it: the
	 * scale constraint of spectral layout (C.2), arranged to come out in units of length.
	 */
	public static Function<Tape, Var> spread(List<RigidBody> nodes, double cx, double cy, double rms) {
		return t -> {
			int n = nodes.size();
			Var sx = t.constant(0), sy = t.constant(0), s2 = t.constant(0);
			for (RigidBody b : nodes) {
				Var x = t.get(b.x()).sub(cx), y = t.get(b.y()).sub(cy);
				sx = sx.add(x);
				sy = sy.add(y);
				s2 = s2.add(x.square()).add(y.square());
			}
			Var r = s2.div(n).sqrt().sub(rms);
			return t.sum(r.square(), sx.div(n).square(), sy.div(n).square()).sqrt();
		};
	}

	/** Coulomb-like repulsion between all pairs of points (C.4). */
	public static Function<Tape, Var> repulsion(List<RigidBody> nodes) {
		return t -> {
			Var e = t.constant(0);
			for (int i = 0; i < nodes.size(); i++) {
				Var x = t.get(nodes.get(i).x()), y = t.get(nodes.get(i).y());
				for (int j = 0; j < i; j++) {
					Var dx = x.sub(t.get(nodes.get(j).x())), dy = y.sub(t.get(nodes.get(j).y()));
					Var d2 = dx.square().add(dy.square()).add(1e-5);
					e = e.add(t.custom(d2, 1 / d2.v, -1 / (d2.v * d2.v)));
				}
			}
			return e;
		};
	}

	/** Zero when each pair of nodes joined by an edge is at the given distance (C.4). */
	public static Function<Tape, Var> springs(List<RigidBody> nodes, int[][] edges, double rest) {
		return t -> {
			Var e = t.constant(0);
			for (int[] ij : edges) {
				RigidBody a = nodes.get(ij[0]), b = nodes.get(ij[1]);
				e = e.add(t.hypot(t.get(a.x()).sub(t.get(b.x())), t.get(a.y()).sub(t.get(b.y()))).sub(rest).square());
			}
			return e;
		};
	}

	/**
	 * Stochastic neighbour embedding (C.3): places bodies with similar feature vectors near each other.
	 *
	 * @param features one row per body
	 * @param sigma    neighbourhood radius in feature space
	 * @param scale    neighbourhood radius in the layout
	 */
	public static Function<Tape, Var> embedding(List<RigidBody> bodies, double[][] features, double sigma, double scale) {
		int n = bodies.size();
		double[][] p = new double[n][n];
		for (int i = 0; i < n; i++) {
			double[] d2 = new double[n];
			double min = Double.POSITIVE_INFINITY, sum = 0;
			for (int j = 0; j < n; j++) {
				for (int k = 0; k < features[i].length; k++) {
					double d = features[i][k] - features[j][k];
					d2[j] += d * d;
				}
				if (j != i) {
					min = Math.min(min, d2[j]);
				}
			}
			for (int j = 0; j < n; j++) {
				if (j != i) {
					p[i][j] = Math.exp(-(d2[j] - min) / (2 * sigma * sigma)); // shifted, to avoid 0/0
					sum += p[i][j];
				}
			}
			for (int j = 0; j < n; j++) {
				p[i][j] /= sum;
			}
		}
		return t -> {
			Var[] x = new Var[n], y = new Var[n];
			for (int i = 0; i < n; i++) {
				x[i] = t.get(bodies.get(i).x()).div(scale);
				y[i] = t.get(bodies.get(i).y()).div(scale);
			}
			Var e = t.constant(0);
			for (int i = 0; i < n; i++) {
				Var[] a = new Var[n];
				double top = Double.NEGATIVE_INFINITY;
				for (int j = 0; j < n; j++) {
					if (j != i) {
						a[j] = x[i].sub(x[j]).square().add(y[i].sub(y[j]).square()).mul(-0.5);
						top = Math.max(top, a[j].v);
					}
				}
				// sum over j of p log(p/q), with q = exp(a_j) / sum exp(a_k)
				Var z = t.constant(0);
				for (int j = 0; j < n; j++) {
					if (j != i) {
						z = z.add(a[j].sub(top).exp());
					}
				}
				e = e.add(z.log()).add(top);
				for (int j = 0; j < n; j++) {
					if (j != i && p[i][j] > 0) {
						e = e.sub(a[j].mul(p[i][j])).add(p[i][j] * Math.log(p[i][j]));
					}
				}
			}
			return e;
		};
	}

	/**
	 * Distortion of a triangle mesh laid flat (C.5): the discrete Dirichlet energy, with the cotangents
	 * of the triangles' original angles as weights. Least when every triangle keeps its shape. Needs an
	 * area constraint to stop it collapsing.
	 *
	 * @param vertices  the x and y of each vertex in the layout
	 * @param triangles vertex indices, three per triangle
	 * @param rest      original vertex positions, in two or three dimensions
	 */
	public static Function<Tape, Var> dirichlet(Param[][] vertices, int[][] triangles, double[][] rest) {
		double[][] w = new double[triangles.length][3];
		for (int k = 0; k < triangles.length; k++) {
			for (int c = 0; c < 3; c++) {
				double[] o = rest[triangles[k][c]], a = rest[triangles[k][(c + 1) % 3]], b = rest[triangles[k][(c + 2) % 3]];
				double dot = 0, aa = 0, bb = 0;
				for (int d = 0; d < o.length; d++) {
					dot += (a[d] - o[d]) * (b[d] - o[d]);
					aa += (a[d] - o[d]) * (a[d] - o[d]);
					bb += (b[d] - o[d]) * (b[d] - o[d]);
				}
				w[k][c] = 0.5 * dot / Math.sqrt(aa * bb - dot * dot); // half the cotangent at corner c
			}
		}
		return t -> {
			Var[][] p = new Var[vertices.length][];
			for (int i = 0; i < p.length; i++) {
				p[i] = new Var[] { t.get(vertices[i][0]), t.get(vertices[i][1]) };
			}
			Var e = t.constant(0);
			for (int k = 0; k < triangles.length; k++) {
				for (int c = 0; c < 3; c++) {
					Var[] a = p[triangles[k][(c + 1) % 3]], b = p[triangles[k][(c + 2) % 3]];
					e = e.add(a[0].sub(b[0]).square().add(a[1].sub(b[1]).square()).mul(w[k][c]));
				}
			}
			return e;
		};
	}

	/** Signed area of a polygon by the shoelace formula, positive if anticlockwise. */
	public static Var area(Tape t, FlexibleBody polygon) {
		int n = polygon.vertexCount();
		Var[] x = xs(t, polygon), y = ys(t, polygon);
		Var a = t.constant(0);
		for (int i = 0; i < n; i++) {
			int j = (i + 1) % n;
			a = a.add(x[i].mul(y[j])).sub(x[j].mul(y[i]));
		}
		return a.mul(0.5);
	}

	private static Var[] lengths(Tape t, FlexibleBody c) {
		Var[] x = xs(t, c), y = ys(t, c), l = new Var[x.length - 1];
		for (int i = 0; i < l.length; i++) {
			l[i] = t.hypot(x[i + 1].sub(x[i]), y[i + 1].sub(y[i]));
		}
		return l;
	}

	private static Var[] xs(Tape t, FlexibleBody c) {
		Var[] v = new Var[c.vertexCount()];
		for (int i = 0; i < v.length; i++) {
			v[i] = t.get(c.x(i));
		}
		return v;
	}

	private static Var[] ys(Tape t, FlexibleBody c) {
		Var[] v = new Var[c.vertexCount()];
		for (int i = 0; i < v.length; i++) {
			v[i] = t.get(c.y(i));
		}
		return v;
	}
}
