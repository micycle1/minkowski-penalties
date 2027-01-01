package minkowskipenalties;

import org.locationtech.jts.geom.Geometry;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.function.BiFunction;

/**
 * A shape whose every vertex can move, either independently or as a function of some smaller set of
 * parameters (paper §1.1, "Param").
 */
public final class FlexibleBody extends Body {

	private final Param[] params;
	/** Null when the parameters are the vertex coordinates themselves. */
	private final BiFunction<Tape, Var[], Var[]> map;
	private final Tape tape = new Tape();
	private Var[] out;
	private final double[] xy;
	private List<Body> edges;

	FlexibleBody(Layout layout, Shape shape, Param[] params, BiFunction<Tape, Var[], Var[]> map) {
		super(layout, shape);
		if (map == null && params.length != shape.xy.length) {
			throw new IllegalArgumentException("need " + shape.xy.length + " coordinates, got " + params.length);
		}
		this.map = map;
		this.params = params;
		xy = new double[shape.xy.length];
	}

	public int vertexCount() {
		return xy.length / 2;
	}

	/** The i-th parameter: for a plain vertex body these are x0, y0, x1, y1, ... */
	public Param param(int i) {
		return params[i];
	}

	/** The x coordinate of vertex i. Only for bodies whose parameters are their vertices. */
	public Param x(int i) {
		return vertex(2 * i);
	}

	/** The y coordinate of vertex i. Only for bodies whose parameters are their vertices. */
	public Param y(int i) {
		return vertex(2 * i + 1);
	}

	private Param vertex(int i) {
		if (map != null) {
			throw new IllegalStateException("this body's vertices are computed from other parameters");
		}
		return params[i];
	}

	@Override
	public Geometry geometry() {
		update(layout.x);
		return shape.toGeometry(xy, radius);
	}

	@Override
	void update(double[] x) {
		if (map == null) {
			for (int i = 0; i < xy.length; i++) {
				xy[i] = params[i].at(x);
			}
		} else {
			tape.reset(x);
			Var[] in = new Var[params.length];
			for (int i = 0; i < in.length; i++) {
				in[i] = tape.get(params[i]);
			}
			out = map.apply(tape, in);
			if (out.length != xy.length) {
				throw new IllegalStateException("expected " + xy.length + " coordinates, got " + out.length);
			}
			for (int i = 0; i < xy.length; i++) {
				xy[i] = out[i].v;
			}
		}
		// work relative to the first vertex, for precision
		tx = xy[0];
		ty = xy[1];
		double[] local = new double[xy.length];
		for (int i = 0; i < xy.length; i += 2) {
			local[i] = xy[i] - tx;
			local[i + 1] = xy[i + 1] - ty;
		}
		setRegion(new Region(shape, local, false));
	}

	@Override
	Region buildComplement() {
		if (shape.radius > 0) {
			throw new UnsupportedOperationException("a flexible container cannot have a rounding radius");
		}
		double[] local = new double[xy.length];
		for (int i = 0; i < xy.length; i += 2) {
			local[i] = xy[i] - tx;
			local[i + 1] = xy[i + 1] - ty;
		}
		return new Region(shape, local, true);
	}

	@Override
	void pull(Shape s, int i0, int i1, double t, double gx, double gy, double[] x, double[] grad) {
		coordinate(2 * i0, (1 - t) * gx, grad);
		coordinate(2 * i0 + 1, (1 - t) * gy, grad);
		if (t != 0) {
			coordinate(2 * i1, t * gx, grad);
			coordinate(2 * i1 + 1, t * gy, grad);
		}
	}

	private void coordinate(int i, double g, double[] grad) {
		if (map == null) {
			params[i].addGradient(g, grad);
		} else {
			tape.seed(out[i], g);
		}
	}

	@Override
	void pullRadius(double g, double[] grad) {
	}

	@Override
	void flush(double[] grad) {
		if (map != null) {
			tape.backward(grad);
		}
	}

	/** Mostly a common translation, so that a smooth curve is not turned into a jagged one. */
	@Override
	void jiggle(double[] x, double size, Random random) {
		if (map == null) {
			double dx = size * random.nextGaussian(), dy = size * random.nextGaussian();
			for (int i = 0; i < params.length; i++) {
				params[i].shift(x, i % 2 == 0 ? dx : dy);
			}
			size *= Math.min(1, 4.0 / params.length);
		}
		for (Param p : params) {
			p.jiggle(x, size, random);
		}
	}

	/**
	 * The edges of this body, as bodies in their own right that move with it. Constraining these
	 * instead of the whole makes a long curve bend out of the way where it is in the way, whereas a
	 * constraint on the whole acts only on the place where it would be easiest to shift it all.
	 */
	public List<Body> edges() {
		if (edges == null) {
			edges = new ArrayList<>();
			for (Shape.Loop l : shape.loops) {
				int n = l.idx().length, m = l.kind() == Shape.Kind.PATH ? n - 1 : l.kind() == Shape.Kind.POINT ? 0 : n;
				for (int i = 0; i < m; i++) {
					Edge e = new Edge(this, l.idx()[i], l.idx()[(i + 1) % n]);
					edges.add(e);
					layout.registerDerived(e);
				}
			}
		}
		return Collections.unmodifiableList(edges);
	}

	List<Body> edgesIfAny() {
		return edges == null ? List.of() : edges;
	}

	private static final class Edge extends Body {

		private static final Shape SEGMENT = Shape.segment(1);

		private final FlexibleBody owner;
		private final int a, b;

		Edge(FlexibleBody owner, int a, int b) {
			super(owner.layout, SEGMENT.rounded(owner.shape.radius));
			this.owner = owner;
			this.a = a;
			this.b = b;
		}

		@Override
		public Geometry geometry() {
			owner.update(layout.x);
			update(layout.x);
			return shape.toGeometry(new double[] { tx, ty, tx + region.x[1 % region.n], ty + region.y[1 % region.n] }, radius);
		}

		/** The layout updates owners before their edges. */
		@Override
		void update(double[] x) {
			tx = owner.xy[2 * a];
			ty = owner.xy[2 * a + 1];
			setRegion(new Region(shape, new double[] { 0, 0, owner.xy[2 * b] - tx, owner.xy[2 * b + 1] - ty }, false));
		}

		@Override
		void pull(Shape s, int i0, int i1, double t, double gx, double gy, double[] x, double[] grad) {
			double u = i0 + t * (i1 - i0);
			owner.pull(owner.shape, a, b, u, gx, gy, x, grad);
		}

		@Override
		void pullRadius(double g, double[] grad) {
		}

		@Override
		void jiggle(double[] x, double size, Random random) {
			owner.jiggle(x, size, random);
		}

		@Override
		Region buildComplement() {
			throw new UnsupportedOperationException("an edge cannot contain anything");
		}

		@Override
		boolean shapeIsConstant() {
			return false;
		}
	}

	@Override
	boolean shapeIsConstant() {
		return false;
	}
}
