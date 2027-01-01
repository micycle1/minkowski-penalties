package minkowskipenalties;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.math.Vector2D;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;
import org.locationtech.jts.triangulate.polygon.ConstrainedDelaunayTriangulator;

import java.util.ArrayList;
import java.util.List;

/** One-off Minkowski operations on JTS geometries. */
public final class Minkowski {

	private Minkowski() {
	}

	/**
	 * Signed distance between two geometries: the gap between them if they are apart, or minus the
	 * shortest translation that would separate them if they overlap. This is phi_C(0) in the paper.
	 */
	public static double penetrationDepth(Geometry a, Geometry b) {
		return contact(a, b, false).phi;
	}

	/**
	 * Clearance of a geometry within a container: the distance from it to the container's boundary if
	 * it is inside, or minus the shortest translation that would put it inside. If no translation
	 * would, minus the greatest distance by which it protrudes.
	 */
	public static double containmentDepth(Geometry container, Geometry content) {
		return contact(container, content, true).phi;
	}

	/** The shortest translation of b which takes it out of a; zero if they are already apart. */
	public static Vector2D separate(Geometry a, Geometry b) {
		return escape(contact(a, b, false));
	}

	/**
	 * The shortest translation which puts the content inside the container; zero if it already is. If
	 * the content does not fit, the translation which brings in the part that protrudes furthest.
	 */
	public static Vector2D moveInside(Geometry container, Geometry content) {
		return escape(contact(container, content, true));
	}

	private static Vector2D escape(Contact c) {
		double x = 0, y = 0;
		if (c.phi < 0) {
			// a crossing reports two contacts, whose forces add up to the direction
			for (int k = 0; k < c.count; k++) {
				x += c.phi * c.gx[k];
				y += c.phi * c.gy[k];
			}
		}
		return new Vector2D(x, y);
	}

	private static Contact contact(Geometry a, Geometry b, boolean container) {
		// local coordinates, so that far-from-origin (e.g. projected map) input keeps its precision
		Coordinate o = a.getCoordinate();
		Shape p = Shape.of(a).translated(-o.x, -o.y), q = Shape.of(b).translated(-o.x, -o.y);
		return PenetrationDepth.evaluate(new Region(p, p.xy, container), new Region(q, q.xy, false), 0, 0,
				Double.POSITIVE_INFINITY, MinkowskiDifference::new);
	}

	/** The set of all sums of a point of a and a point of b. Accepts polygons, lines and points. */
	public static Geometry sum(Geometry a, Geometry b) {
		List<Coordinate[]> pa = new ArrayList<>(), pb = new ArrayList<>();
		convexPieces(a, pa);
		convexPieces(b, pb);
		List<Geometry> parts = new ArrayList<>(pa.size() * pb.size());
		for (Coordinate[] u : pa) {
			for (Coordinate[] v : pb) {
				Coordinate[] c = new Coordinate[u.length * v.length];
				int n = 0;
				for (Coordinate s : u) {
					for (Coordinate t : v) {
						c[n++] = new Coordinate(s.x + t.x, s.y + t.y);
					}
				}
				parts.add(a.getFactory().createMultiPointFromCoords(c).convexHull());
			}
		}
		return OverlayNGRobust.union(parts, a.getFactory());
	}

	/** The set of all differences of a point of a and a point of b, i.e. the sum of a and -b. */
	public static Geometry difference(Geometry a, Geometry b) {
		return sum(a, AffineTransformation.scaleInstance(-1, -1).transform(b));
	}

	/**
	 * The translations under which the content fits in the container (its "inner fit polygon"). Add
	 * any of these to the content's coordinates and it lies inside. Empty if it does not fit.
	 */
	public static Geometry innerFit(Geometry container, Geometry content) {
		Envelope e = container.getEnvelopeInternal(), f = content.getEnvelopeInternal();
		double m = 2 * (e.getDiameter() + f.getDiameter());
		Envelope frame = new Envelope(e);
		frame.expandBy(m);
		Geometry outside = OverlayNGRobust.overlay(container.getFactory().toGeometry(frame), container, OverlayNG.DIFFERENCE);
		// a translation t is forbidden if (content + t) meets the outside, i.e. t is in outside - content
		Envelope candidates = new Envelope(e.getMinX() - f.getMinX(), e.getMaxX() - f.getMaxX(), e.getMinY() - f.getMinY(),
				e.getMaxY() - f.getMaxY());
		if (e.getWidth() < f.getWidth() || e.getHeight() < f.getHeight()) {
			return container.getFactory().createPolygon();
		}
		return OverlayNGRobust.overlay(container.getFactory().toGeometry(candidates), difference(outside, content),
				OverlayNG.DIFFERENCE);
	}

	private static void convexPieces(Geometry g, List<Coordinate[]> out) {
		if (g.isEmpty()) {
			return;
		}
		if (g instanceof Polygon p) {
			Geometry tris = ConstrainedDelaunayTriangulator.triangulate(p);
			for (int i = 0; i < tris.getNumGeometries(); i++) {
				Coordinate[] c = tris.getGeometryN(i).getCoordinates();
				out.add(new Coordinate[] { c[0], c[1], c[2] });
			}
		} else if (g instanceof LineString l) {
			Coordinate[] c = l.getCoordinates();
			for (int i = 0; i + 1 < c.length; i++) {
				out.add(new Coordinate[] { c[i], c[i + 1] });
			}
		} else if (g instanceof Point) {
			out.add(g.getCoordinates());
		} else {
			for (int i = 0; i < g.getNumGeometries(); i++) {
				convexPieces(g.getGeometryN(i), out);
			}
		}
	}
}
