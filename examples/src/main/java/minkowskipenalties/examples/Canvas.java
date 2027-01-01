package minkowskipenalties.examples;

import minkowskipenalties.Glyphs;

import org.locationtech.jts.awt.ShapeWriter;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.util.AffineTransformation;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.geom.Path2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.Random;

import javax.imageio.ImageIO;

/** The least Java2D needed to draw JTS geometries. */
final class Canvas {

	static final GeometryFactory GF = new GeometryFactory();
	static final Color CREAM = new Color(0xFDF8E8), REGION = new Color(0xC9C6C1), INK = new Color(0x1D1B2E);

	private static final double SUPERSAMPLE = 2;

	final BufferedImage image;
	final Graphics2D g;

	Canvas(double w, double h, Color background) {
		image = new BufferedImage((int) (w * SUPERSAMPLE), (int) (h * SUPERSAMPLE), BufferedImage.TYPE_INT_RGB);
		g = image.createGraphics();
		g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
		g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
		g.setColor(background);
		g.fillRect(0, 0, image.getWidth(), image.getHeight());
		g.scale(SUPERSAMPLE, SUPERSAMPLE);
	}

	Canvas fill(Geometry s, Color c) {
		g.setColor(c);
		g.fill(new ShapeWriter().toShape(s));
		return this;
	}

	Canvas stroke(Geometry s, Color c, double width) {
		g.setColor(c);
		g.setStroke(new BasicStroke((float) width, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
		g.draw(new ShapeWriter().toShape(s));
		return this;
	}

	/** Draws a polyline as a Catmull-Rom spline, as the paper does for its elastic curves. */
	Canvas spline(Geometry line, Color c, double width) {
		Coordinate[] p = line.getCoordinates();
		Path2D path = new Path2D.Double();
		path.moveTo(p[0].x, p[0].y);
		for (int i = 0; i + 1 < p.length; i++) {
			Coordinate a = p[Math.max(0, i - 1)], b = p[i], d = p[i + 1], e = p[Math.min(p.length - 1, i + 2)];
			path.curveTo(b.x + (d.x - a.x) / 6, b.y + (d.y - a.y) / 6, d.x - (e.x - b.x) / 6, d.y - (e.y - b.y) / 6, d.x, d.y);
		}
		g.setColor(c);
		g.setStroke(new BasicStroke((float) width, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
		g.draw(path);
		return this;
	}

	void save(String name) {
		File dir = new File(System.getProperty("out", "output"));
		dir.mkdirs();
		File f = new File(dir, name + ".png");
		try {
			ImageIO.write(image, "png", f);
		} catch (IOException e) {
			throw new UncheckedIOException(e);
		}
		System.out.println("  wrote " + f);
	}

	/** Text outlines, scaled so that a capital H is {@code capHeight} tall, with top left at (x,y). */
	static Geometry text(String s, Font font, double capHeight, double x, double y) {
		Font f = font.deriveFont(200f);
		double k = capHeight / Glyphs.text("H", f, 1).getEnvelopeInternal().getHeight();
		// coarse flattening: the paper uses about six points per Bezier segment
		Geometry g = Glyphs.text(s, f, Math.max(0.6, 0.12 / k));
		var e = g.getEnvelopeInternal();
		return new AffineTransformation(k, 0, x - k * e.getMinX(), 0, k, y - k * e.getMinY()).transform(g);
	}

	static Color palette(Random r) {
		return palette(r.nextDouble());
	}

	/** Purple through blue and teal to green: roughly the paper's colours. */
	static Color palette(double t) {
		int[] c = { 0x5B3FD6, 0x3E5BE8, 0x2F8DF0, 0x35B8E0, 0x3FD6B4, 0x5CE07F, 0xB04FE0 };
		double u = Math.max(0, Math.min(0.99999, t)) * (c.length - 1);
		Color a = new Color(c[(int) u]), b = new Color(c[(int) u + 1]);
		double f = u - (int) u;
		return new Color((int) (a.getRed() + f * (b.getRed() - a.getRed())), (int) (a.getGreen() + f * (b.getGreen() - a.getGreen())),
				(int) (a.getBlue() + f * (b.getBlue() - a.getBlue())));
	}

	static Color alpha(Color c, int a) {
		return new Color(c.getRed(), c.getGreen(), c.getBlue(), a);
	}
}
