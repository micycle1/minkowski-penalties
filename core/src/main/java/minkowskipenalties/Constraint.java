package minkowskipenalties;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;
import java.util.function.BiPredicate;

/**
 * A geometric predicate on pairs of bodies, and its penalty (paper §3):
 *
 * <pre>
 *   disjoint   max(0, padding - phi)
 *   overlap    max(0, phi + padding)
 *   tangent    |phi - padding|
 *   contains   disjoint, from the complement of the container
 * </pre>
 *
 * where phi is the signed distance from the origin to the boundary of the Minkowski difference,
 * less the rounding radii of the two shapes.
 */
public final class Constraint {

	enum Type {
		DISJOINT, OVERLAP, TANGENT, CONTAINS, INSCRIBED
	}

	/** A pair of bodies which break a constraint, and by how much. */
	public record Violation(Constraint constraint, Body a, Body b, double amount) {
	}

	/**
	 * One evaluated pair.
	 *
	 * @param penalty the P of the paper, used by the optimiser
	 * @param sign    dP/dphi
	 * @param amount  the violation in layout units; differs from P only for a misfit
	 */
	record Term(Body a, Body b, Contact contact, double penalty, int sign, boolean container, double amount) {
	}

	/**
	 * Extra weight on the protrusion of a shape too big for its container, if the shape or the
	 * container can change. As such a shape improves until it does fit somewhere, its penalty switches
	 * from protrusion to the distance to that place, which is the larger. Without the extra weight that
	 * is a step up, and descent stops in front of it. With it, the step is down. (The value hardly
	 * matters: 10 and 1e9 do equally well.)
	 */
	private static final double MISFIT = 10;

	private final Layout layout;
	final Type type;
	/** For containment, {@code as} are the containers. */
	final List<Body> as, bs;
	private final boolean all;
	private double padding;
	private double weight = 1;
	private BiPredicate<Body, Body> filter;

	Constraint(Layout layout, Type type, Collection<? extends Body> as, Collection<? extends Body> bs) {
		this.layout = layout;
		this.type = type;
		this.as = new ArrayList<>(as);
		all = bs == null;
		this.bs = all ? this.as : new ArrayList<>(bs);
	}

	/**
	 * The gap to leave between the shapes. For overlap, the depth by which they must overlap. May be
	 * changed at any time, e.g. animated.
	 */
	public Constraint padding(double p) {
		padding = p;
		layout.touch();
		return this;
	}

	/** Relative strength of this constraint when not everything can be satisfied at once. */
	public Constraint weight(double w) {
		weight = w;
		layout.touch();
		return this;
	}

	/** Adds a body to the group; with two groups, or a container and its contents, to the second. */
	public Constraint include(Body b) {
		bs.add(b);
		layout.touch();
		return this;
	}

	/** Restricts the constraint to pairs that pass the test. */
	public Constraint onlyIf(BiPredicate<Body, Body> f) {
		filter = f;
		layout.touch();
		return this;
	}

	double weight() {
		return weight;
	}

	/** Lists the pairs which might violate this constraint. */
	void candidates(List<Body[]> out, double slack) {
		if (type != Type.DISJOINT) {
			for (int i = 0; i < as.size(); i++) {
				for (int j = all ? i + 1 : 0; j < bs.size(); j++) {
					offer(as.get(i), bs.get(j), out);
				}
			}
			return;
		}
		// Sweep and prune: the penalty vanishes unless the padded bounding boxes meet. (The paper
		// suggests a spatial hash for this; a sweep needs no cell size.)
		double r = (padding + slack) / 2;
		if (all) {
			Body[] s = as.toArray(new Body[0]);
			Arrays.sort(s, (a, b) -> Double.compare(minX(a), minX(b)));
			for (int i = 0; i < s.length; i++) {
				double end = maxX(s[i]) + 2 * r;
				for (int j = i + 1; j < s.length && minX(s[j]) <= end; j++) {
					if (minY(s[j]) <= maxY(s[i]) + 2 * r && minY(s[i]) <= maxY(s[j]) + 2 * r) {
						offer(s[i], s[j], out);
					}
				}
			}
		} else {
			for (Body a : as) {
				for (Body b : bs) {
					if (minX(a) <= maxX(b) + 2 * r && minX(b) <= maxX(a) + 2 * r && minY(a) <= maxY(b) + 2 * r
							&& minY(b) <= maxY(a) + 2 * r) {
						offer(a, b, out);
					}
				}
			}
		}
	}

	private void offer(Body a, Body b, List<Body[]> out) {
		if (a != b && (filter == null || filter.test(a, b))) {
			out.add(new Body[] { a, b });
		}
	}

	private static double minX(Body b) {
		return b.tx + b.region.minX - b.radius;
	}

	private static double maxX(Body b) {
		return b.tx + b.region.maxX + b.radius;
	}

	private static double minY(Body b) {
		return b.ty + b.region.minY - b.radius;
	}

	private static double maxY(Body b) {
		return b.ty + b.region.maxY + b.radius;
	}

	/**
	 * Evaluates one pair.
	 *
	 * @param slack extra margin demanded of inequality constraints
	 * @return null if the constraint is satisfied
	 */
	Term evaluate(Body a, Body b, double slack, PenetrationDepth.Differences cache) {
		double dx = b.tx - a.tx, dy = b.ty - a.ty;
		boolean container = type == Type.CONTAINS || type == Type.INSCRIBED;
		double offset;
		Contact c;
		boolean misfit = false;
		double pad = type == Type.INSCRIBED || type == Type.TANGENT ? padding : padding + slack;
		double cutoff = type == Type.DISJOINT || type == Type.CONTAINS ? pad : Double.POSITIVE_INFINITY;
		if (container && a.isDisk()) {
			c = insideDisk(b.region, dx - a.region.x[0], dy - a.region.y[0]);
			offset = a.radius - b.radius;
		} else if (container) {
			c = PenetrationDepth.evaluate(a.complementRegion(), b.region, dx, dy, cutoff + b.radius, cache);
			if (c != null && c.protrusion && !(a.shapeIsConstant() && b.shapeIsConstant())) {
				c.scale(MISFIT);
				misfit = true;
			}
			offset = -b.radius;
		} else {
			c = PenetrationDepth.evaluate(a.region, b.region, dx, dy, cutoff + a.radius + b.radius, cache);
			offset = -a.radius - b.radius;
		}
		if (c == null) {
			return null;
		}
		double phi = c.phi + offset;
		double v;
		int sign;
		switch (type) {
			case DISJOINT, CONTAINS -> {
				v = pad - phi;
				sign = -1;
			}
			case OVERLAP -> {
				v = phi + pad;
				sign = 1;
			}
			default -> {
				v = Math.abs(phi - pad);
				sign = phi >= pad ? 1 : -1;
			}
		}
		return v > 0 ? new Term(a, b, c, v, sign, container, misfit ? v / MISFIT : v) : null;
	}

	/** phi for a disk of radius zero: minus the distance to the farthest vertex. */
	private static Contact insideDisk(Region q, double dx, double dy) {
		int far = 0;
		double best = -1;
		for (int j = 0; j < q.n; j++) {
			double d = Math.hypot(q.x[j] + dx, q.y[j] + dy);
			if (d > best) {
				best = d;
				far = j;
			}
		}
		Contact c = new Contact(-best);
		if (best > 0) {
			double gx = (q.x[far] + dx) / best, gy = (q.y[far] + dy) / best;
			c.add(0, 0, 0, q.src[far], q.src[far], 0, gx, gy);
		}
		return c;
	}

	/** Adds d(term)/d(parameters), times w, to the gradient. */
	static void accumulate(Term t, double w, double[] x, double[] grad) {
		Contact c = t.contact;
		double s = w * t.sign;
		Shape as = t.container ? t.a.containerShape() : t.a.shape;
		for (int k = 0; k < c.count; k++) {
			t.a.pull(as, c.p0[k], c.p1[k], c.pt[k], s * c.gx[k], s * c.gy[k], x, grad);
			t.b.pull(t.b.shape, c.q0[k], c.q1[k], c.qt[k], -s * c.gx[k], -s * c.gy[k], x, grad);
		}
		if (t.a.radius > 0 && !(t.container && !t.a.isDisk())) {
			t.a.pullRadius(t.container ? s : -s, grad);
		}
		if (t.b.radius > 0) {
			t.b.pullRadius(-s, grad);
		}
	}
}
