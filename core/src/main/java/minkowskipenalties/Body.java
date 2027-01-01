package minkowskipenalties;

import org.locationtech.jts.geom.Geometry;

import java.util.Random;

/** A shape placed in a {@link Layout}, together with whatever about it may vary. */
public abstract class Body {

	final Layout layout;
	final Shape shape;
	private Object userData;

	// State at the point last passed to update(): the region is relative to (tx,ty).
	Region region;
	private Region complement;
	double tx, ty, radius;

	Body(Layout layout, Shape shape) {
		this.layout = layout;
		this.shape = shape;
		this.radius = shape.radius;
	}

	/** The body's current outline, in layout coordinates. */
	public abstract Geometry geometry();

	/** The template this body was made from. */
	public Shape shape() {
		return shape;
	}

	public Object userData() {
		return userData;
	}

	public Body userData(Object o) {
		userData = o;
		return this;
	}

	abstract void update(double[] x);

	/** Adds the effect of a force (gx,gy) at the point t of the way from vertex i0 to i1. */
	abstract void pull(Shape s, int i0, int i1, double t, double gx, double gy, double[] x, double[] grad);

	/** Adds the effect of a derivative g with respect to the rounding radius. */
	abstract void pullRadius(double g, double[] grad);

	/** Called once per evaluation, after all forces have been added. */
	void flush(double[] grad) {
	}

	/** Perturbs the body's free parameters by about the given distance. */
	abstract void jiggle(double[] x, double size, Random random);

	/** False if any coordinate is NaN, infinite, or so large that arithmetic on it would overflow. */
	final boolean isSane() {
		double size = Math.max(Math.max(-region.minX, region.maxX), Math.max(-region.minY, region.maxY));
		return Math.max(Math.max(Math.abs(tx), Math.abs(ty)), Math.max(size, radius)) < 1e60;
	}

	void setRegion(Region r) {
		if (r != region) {
			region = r;
			complement = null;
		}
	}

	/** The outside of this body, for containment. */
	Region complementRegion() {
		if (complement == null) {
			complement = buildComplement();
		}
		return complement;
	}

	/** The shape whose vertices the complement region refers to. */
	Shape containerShape() {
		return shape;
	}

	/** True if this body, as a container, is an exact disk. */
	final boolean isDisk() {
		return shape.isPoint();
	}

	abstract Region buildComplement();

	/** Can derived geometry be kept between evaluations? */
	abstract boolean shapeIsConstant();
}
