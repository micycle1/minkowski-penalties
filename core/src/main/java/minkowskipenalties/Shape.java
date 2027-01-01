package minkowskipenalties;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.operation.valid.IsValidOp;
import org.locationtech.jts.operation.valid.TopologyValidationError;

import java.util.ArrayList;
import java.util.List;

/**
 * An immutable shape: some vertices, the rings / open paths / points that connect them, and a
 * rounding radius.
 *
 * <p>The radius means "this geometry, Minkowski-summed with a disk". It costs nothing to evaluate,
 * because summing with a disk merely offsets the signed distance (paper, §3 "Padding" and
 * Appendix A.3). A circle is therefore a point with a radius, a capsule is a segment with a radius,
 * and a rounded rectangle is a smaller rectangle with a radius. All three are exact, not
 * polygonised.
 */
public final class Shape {

	enum Kind {
		SHELL, HOLE, PATH, POINT
	}

	/** One connected piece of boundary, as indices into the vertex array (not explicitly closed). */
	record Loop(Kind kind, int[] idx) {
	}

	static final GeometryFactory GF = new GeometryFactory();

	/** Interleaved x,y. */
	final double[] xy;
	final Loop[] loops;
	final double radius;

	Shape(double[] xy, Loop[] loops, double radius) {
		if (!(radius >= 0)) {
			throw new IllegalArgumentException("radius must be >= 0, got " + radius);
		}
		for (double v : xy) {
			if (!Double.isFinite(v)) {
				throw new IllegalArgumentException("non-finite coordinate");
			}
		}
		this.xy = xy;
		this.loops = loops;
		this.radius = radius;
	}

	/**
	 * Wraps any JTS geometry. Polygons (with holes) are solid regions; LineStrings are open curves
	 * with no inside; Points are points. Multi-geometries and collections move as one shape.
	 *
	 * @throws IllegalArgumentException if a polygon is invalid in the JTS sense
	 */
	public static Shape of(Geometry g) {
		if (g.isEmpty()) {
			throw new IllegalArgumentException("empty geometry");
		}
		if (g.getDimension() == 2) {
			TopologyValidationError err = new IsValidOp(g).getValidationError();
			if (err != null) {
				// which side is "inside" would be anyone's guess, and penalties would push the wrong way
				throw new IllegalArgumentException(
						"invalid polygon: " + err + ". Repair it first, e.g. with JTS's GeometryFixer (or Glyphs, for text)");
			}
		}
		List<Coordinate> verts = new ArrayList<>();
		List<Loop> loops = new ArrayList<>();
		collect(g, verts, loops);
		double[] xy = new double[verts.size() * 2];
		for (int i = 0; i < verts.size(); i++) {
			xy[2 * i] = verts.get(i).x;
			xy[2 * i + 1] = verts.get(i).y;
		}
		return new Shape(xy, loops.toArray(new Loop[0]), 0);
	}

	private static void collect(Geometry g, List<Coordinate> verts, List<Loop> loops) {
		if (g.isEmpty()) {
			return;
		}
		if (g instanceof Polygon p) {
			addLoop(Kind.SHELL, p.getExteriorRing().getCoordinates(), true, verts, loops);
			for (int i = 0; i < p.getNumInteriorRing(); i++) {
				addLoop(Kind.HOLE, p.getInteriorRingN(i).getCoordinates(), true, verts, loops);
			}
		} else if (g instanceof LineString l) {
			addLoop(Kind.PATH, l.getCoordinates(), false, verts, loops);
		} else if (g instanceof Point p) {
			addLoop(Kind.POINT, p.getCoordinates(), false, verts, loops);
		} else {
			for (int i = 0; i < g.getNumGeometries(); i++) {
				collect(g.getGeometryN(i), verts, loops);
			}
		}
	}

	private static void addLoop(Kind kind, Coordinate[] c, boolean dropLast, List<Coordinate> verts, List<Loop> loops) {
		int n = dropLast ? c.length - 1 : c.length;
		int[] idx = new int[n];
		for (int i = 0; i < n; i++) {
			idx[i] = verts.size();
			verts.add(c[i]);
		}
		loops.add(new Loop(kind, idx));
	}

	/** An exact circle centred on the origin. */
	public static Shape circle(double r) {
		return new Shape(new double[2], new Loop[] { new Loop(Kind.POINT, new int[] { 0 }) }, r);
	}

	/** Axis-aligned rectangle centred on the origin. */
	public static Shape rectangle(double w, double h) {
		double a = w / 2, b = h / 2;
		return polygon(-a, -b, a, -b, a, b, -a, b);
	}

	/** Rectangle of overall size w x h with exact circular corners, centred on the origin. */
	public static Shape roundedRectangle(double w, double h, double r) {
		if (2 * r >= Math.min(w, h)) {
			return w >= h ? capsule(w - h, h / 2) : path(0, -(h - w) / 2, 0, (h - w) / 2).rounded(w / 2);
		}
		return rectangle(w - 2 * r, h - 2 * r).rounded(r);
	}

	/** Regular n-gon with circumradius r, centred on the origin. */
	public static Shape regularPolygon(int n, double r) {
		double[] xy = new double[2 * n];
		for (int i = 0; i < n; i++) {
			double a = 2 * Math.PI * i / n + Math.PI / 2;
			xy[2 * i] = r * Math.cos(a);
			xy[2 * i + 1] = r * Math.sin(a);
		}
		return polygon(xy);
	}

	/** Horizontal line segment centred on the origin. */
	public static Shape segment(double length) {
		return path(-length / 2, 0, length / 2, 0);
	}

	/** Horizontal segment of the given length thickened by r; the overall length is length + 2r. */
	public static Shape capsule(double length, double r) {
		return length <= 0 ? circle(r) : segment(length).rounded(r);
	}

	/** Simple polygon from x0,y0,x1,y1,... (do not repeat the first vertex). */
	public static Shape polygon(double... xy) {
		if (xy.length < 6 || xy.length % 2 != 0) {
			throw new IllegalArgumentException("a polygon needs at least 3 x,y pairs");
		}
		return new Shape(xy.clone(), new Loop[] { new Loop(Kind.SHELL, range(xy.length / 2)) }, 0);
	}

	/** Open polyline from x0,y0,x1,y1,... */
	public static Shape path(double... xy) {
		if (xy.length < 4 || xy.length % 2 != 0) {
			throw new IllegalArgumentException("a path needs at least 2 x,y pairs");
		}
		return new Shape(xy.clone(), new Loop[] { new Loop(Kind.PATH, range(xy.length / 2)) }, 0);
	}

	private static int[] range(int n) {
		int[] r = new int[n];
		for (int i = 0; i < n; i++) {
			r[i] = i;
		}
		return r;
	}

	/** This shape thickened by r (added to any existing radius), e.g. half a stroke width. */
	public Shape rounded(double r) {
		return new Shape(xy, loops, radius + r);
	}

	public double radius() {
		return radius;
	}

	public int vertexCount() {
		return xy.length / 2;
	}

	Shape translated(double dx, double dy) {
		double[] c = xy.clone();
		for (int i = 0; i < c.length; i += 2) {
			c[i] += dx;
			c[i + 1] += dy;
		}
		return new Shape(c, loops, radius);
	}

	boolean isPoint() {
		return loops.length == 1 && loops[0].kind == Kind.POINT;
	}

	/** Largest distance of any point of the shape from the local origin. */
	double extent() {
		double m = 0;
		for (int i = 0; i < xy.length; i += 2) {
			m = Math.max(m, Math.hypot(xy[i], xy[i + 1]));
		}
		return m + radius;
	}

	/** This shape as a JTS geometry; the radius, if any, is applied with a (polygonised) buffer. */
	public Geometry toGeometry() {
		return toGeometry(xy, radius);
	}

	Geometry toGeometry(double[] c, double r) {
		List<Geometry> parts = new ArrayList<>();
		for (int i = 0; i < loops.length; i++) {
			Loop l = loops[i];
			switch (l.kind) {
				case SHELL -> {
					// holes follow the shell that owns them
					List<org.locationtech.jts.geom.LinearRing> holes = new ArrayList<>();
					while (i + 1 < loops.length && loops[i + 1].kind == Kind.HOLE) {
						holes.add(GF.createLinearRing(coords(c, loops[++i].idx, true)));
					}
					parts.add(GF.createPolygon(GF.createLinearRing(coords(c, l.idx, true)),
							holes.toArray(new org.locationtech.jts.geom.LinearRing[0])));
				}
				case PATH -> parts.add(GF.createLineString(coords(c, l.idx, false)));
				case POINT -> parts.add(GF.createPoint(coords(c, l.idx, false)[0]));
				case HOLE -> throw new IllegalStateException("hole without a shell");
			}
		}
		Geometry g = parts.size() == 1 ? parts.get(0) : GF.buildGeometry(parts);
		return r > 0 ? g.buffer(r, 16) : g;
	}

	private static Coordinate[] coords(double[] c, int[] idx, boolean close) {
		Coordinate[] out = new Coordinate[idx.length + (close ? 1 : 0)];
		for (int i = 0; i < idx.length; i++) {
			out[i] = new Coordinate(c[2 * idx[i]], c[2 * idx[i] + 1]);
		}
		if (close) {
			out[idx.length] = out[0].copy();
		}
		return out;
	}
}
