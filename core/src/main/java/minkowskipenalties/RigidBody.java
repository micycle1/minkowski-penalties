package minkowskipenalties;

import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.util.AffineTransformation;

import java.util.Random;

/**
 * A shape that keeps its form. By default it is fixed; {@link #movable()}, {@link #rotatable()} and
 * {@link #scalable()} free the corresponding parameters.
 */
public final class RigidBody extends Body {

	private Param x, y, angle, logScale;
	private Shape container;
	private double cos = 1, sin, scale = 1;
	private double lastAngle = Double.NaN, lastLogScale = Double.NaN;

	RigidBody(Layout layout, Shape shape, double x, double y) {
		super(layout, shape);
		this.x = layout.constant(x);
		this.y = layout.constant(y);
		angle = layout.constant(0);
		logScale = layout.constant(0);
	}

	/** Lets the solver translate this body. */
	public RigidBody movable() {
		x = free(x, 1);
		y = free(y, 1);
		return this;
	}

	/** Lets the solver rotate this body about its pivot (the centroid, if made from a Geometry). */
	public RigidBody rotatable() {
		double r = shape.extent() - shape.radius;
		if (r > 0) { // a disk on its pivot has no orientation
			angle = free(angle, 1 / r);
		}
		return this;
	}

	/** Lets the solver scale this body, including any rounding radius, about its pivot. */
	public RigidBody scalable() {
		if (shape.extent() > 0) {
			logScale = free(logScale, 1 / shape.extent());
		}
		return this;
	}

	/** Holds this body still while on, whatever freedom it otherwise has. */
	public RigidBody pinned(boolean on) {
		x.freeze(on);
		y.freeze(on);
		angle.freeze(on);
		logScale.freeze(on);
		return this;
	}

	private Param free(Param p, double unit) {
		return p.isFree() ? p : layout.param(p.get(), unit);
	}

	/** Moves the pivot to (x,y). */
	public RigidBody at(double x, double y) {
		this.x.set(x);
		this.y.set(y);
		return this;
	}

	public RigidBody rotated(double radians) {
		angle.set(radians);
		return this;
	}

	public RigidBody scaled(double s) {
		if (!(s > 0)) {
			throw new IllegalArgumentException("scale must be positive");
		}
		logScale.set(Math.log(s));
		return this;
	}

	public Param x() {
		return x;
	}

	public Param y() {
		return y;
	}

	public Param angle() {
		return angle;
	}

	/** Natural logarithm of the scale factor. */
	public Param logScale() {
		return logScale;
	}

	public double scale() {
		return Math.exp(logScale.get());
	}

	/** The current placement; apply it to any artwork drawn in the shape's local coordinates. */
	public AffineTransformation transform() {
		double s = scale(), c = Math.cos(angle.get()) * s, d = Math.sin(angle.get()) * s;
		return new AffineTransformation(c, -d, x.get(), d, c, y.get());
	}

	@Override
	public Geometry geometry() {
		return transform().transform(shape.toGeometry());
	}

	@Override
	void update(double[] v) {
		tx = x.at(v);
		ty = y.at(v);
		double a = angle.at(v), l = logScale.at(v);
		if (a != lastAngle || l != lastLogScale) {
			lastAngle = a;
			lastLogScale = l;
			scale = Math.exp(l);
			cos = Math.cos(a) * scale;
			sin = Math.sin(a) * scale;
			radius = shape.radius * scale;
			setRegion(shapeIsConstant() ? layout.sharedRegion(shape, a, l, false, this::build)
					: build(shape, false));
		}
	}

	@Override
	Region buildComplement() {
		Shape s = containerShape();
		return shapeIsConstant() ? layout.sharedRegion(s, lastAngle, lastLogScale, true, this::build) : build(s, true);
	}

	private Region build(Shape s, boolean complement) {
		double[] c = new double[s.xy.length];
		for (int i = 0; i < c.length; i += 2) {
			c[i] = cos * s.xy[i] - sin * s.xy[i + 1];
			c[i + 1] = sin * s.xy[i] + cos * s.xy[i + 1];
		}
		return new Region(s, c, complement);
	}

	/** A rounded container has no simple complement, so its outline is polygonised (once). */
	@Override
	Shape containerShape() {
		if (shape.radius == 0 || isDisk()) {
			return shape;
		}
		if (container == null) {
			container = Shape.of(shape.toGeometry());
		}
		return container;
	}

	@Override
	void pull(Shape s, int i0, int i1, double t, double gx, double gy, double[] v, double[] grad) {
		x.addGradient(gx, grad);
		y.addGradient(gy, grad);
		if (angle.isFree() || logScale.isFree()) {
			double lx = s.xy[2 * i0] + t * (s.xy[2 * i1] - s.xy[2 * i0]);
			double ly = s.xy[2 * i0 + 1] + t * (s.xy[2 * i1 + 1] - s.xy[2 * i0 + 1]);
			double rx = cos * lx - sin * ly, ry = sin * lx + cos * ly;
			angle.addGradient(rx * gy - ry * gx, grad);
			logScale.addGradient(rx * gx + ry * gy, grad);
		}
	}

	@Override
	void pullRadius(double g, double[] grad) {
		logScale.addGradient(g * radius, grad);
	}

	@Override
	void jiggle(double[] v, double size, Random random) {
		x.jiggle(v, size, random);
		y.jiggle(v, size, random);
		angle.jiggle(v, size, random);
	}

	@Override
	boolean shapeIsConstant() {
		return !angle.isFree() && !logScale.isFree();
	}
}
