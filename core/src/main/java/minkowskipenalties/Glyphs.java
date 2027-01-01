package minkowskipenalties;

import org.locationtech.jts.awt.ShapeReader;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;

import java.awt.Font;
import java.awt.Shape;
import java.awt.font.FontRenderContext;
import java.awt.geom.Area;

/**
 * Converts text and other Java2D shapes to valid JTS polygons.
 *
 * <p>JTS has {@link org.locationtech.jts.awt.FontGlyphReader}, but it tells holes from shells by ring
 * direction, assuming the TrueType convention. OpenType/CFF fonts wind the other way, and for those
 * it returns the counters of letters such as "P" as additional solid polygons.
 */
public final class Glyphs {

	private Glyphs() {
	}

	/**
	 * The outlines of a line of text, with the baseline starting at the origin and y pointing down (as
	 * in Java2D and Processing).
	 *
	 * @param flatness greatest permitted deviation of the polygons from the true curves
	 */
	public static Geometry text(String text, Font font, double flatness) {
		FontRenderContext frc = new FontRenderContext(null, true, true);
		return shape(font.createGlyphVector(frc, text).getOutline(), flatness);
	}

	/** The filled area of any Java2D shape, honouring its winding rule. */
	public static Geometry shape(Shape shape, double flatness) {
		GeometryFactory gf = new GeometryFactory();
		// Area resolves the winding rule and overlaps, leaving nested rings that alternate in and out
		Geometry out = gf.createPolygon();
		for (Object o : ShapeReader.toCoordinates(new Area(shape).getPathIterator(null, flatness))) {
			Coordinate[] ring = (Coordinate[]) o;
			if (ring.length >= 4) {
				out = OverlayNGRobust.overlay(out, gf.createPolygon(ring).buffer(0), OverlayNG.SYMDIFFERENCE);
			}
		}
		return out;
	}
}
