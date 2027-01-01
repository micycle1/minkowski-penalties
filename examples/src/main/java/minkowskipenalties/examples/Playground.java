package minkowskipenalties.examples;

import minkowskipenalties.Constraint;
import minkowskipenalties.Layout;
import minkowskipenalties.RigidBody;
import minkowskipenalties.Shape;
import minkowskipenalties.Solver;

import org.locationtech.jts.awt.ShapeWriter;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Dimension;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.event.KeyAdapter;
import java.awt.event.KeyEvent;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import javax.swing.JFrame;
import javax.swing.JPanel;
import javax.swing.SwingUtilities;
import javax.swing.Timer;

/**
 * Draw a line and it becomes a body; everything else makes way. Drag a body to push the others
 * about. Up and down change the padding, and backspace removes the newest body.
 */
@SuppressWarnings("serial")
public final class Playground extends JPanel {

	private static final int W = 900, H = 700;

	private final Layout layout = new Layout();
	private final List<RigidBody> bodies = new ArrayList<>();
	private final Constraint gap = layout.disjoint(bodies);
	private final Constraint inside = layout.contains(layout.add(Shape.rectangle(W - 20, H - 20), W / 2.0, H / 2.0), bodies);
	private final Solver solver = layout.solver(Solver.Settings.DEFAULT.withPatience(5));
	private double padding = 6;

	private RigidBody held;
	private double grabX, grabY;
	private List<Coordinate> line;

	Playground() {
		setPreferredSize(new Dimension(W, H));
		setBackground(Canvas.CREAM);
		setFocusable(true);
		gap.padding(padding);
		Random r = new Random(7);
		for (int i = 0; i < 40; i++) {
			add(Canvas.text(String.valueOf((char) ('A' + i % 26)), Siggraph.FONT, 40 + 50 * r.nextDouble(),
					0.9 * W * r.nextDouble(), 0.9 * H * r.nextDouble()));
		}
		MouseAdapter mouse = new MouseAdapter() {
			@Override
			public void mousePressed(MouseEvent e) {
				press(e.getX(), e.getY());
			}

			@Override
			public void mouseDragged(MouseEvent e) {
				drag(e.getX(), e.getY());
			}

			@Override
			public void mouseReleased(MouseEvent e) {
				release();
			}
		};
		addMouseListener(mouse);
		addMouseMotionListener(mouse);
		addKeyListener(new KeyAdapter() {
			@Override
			public void keyPressed(KeyEvent e) {
				switch (e.getKeyCode()) {
					case KeyEvent.VK_UP -> gap.padding(padding += 1);
					case KeyEvent.VK_DOWN -> gap.padding(padding = Math.max(0, padding - 1));
					case KeyEvent.VK_BACK_SPACE -> {
						if (!bodies.isEmpty()) {
							layout.remove(bodies.remove(bodies.size() - 1));
						}
					}
					default -> {
					}
				}
			}
		});
	}

	final RigidBody add(Geometry g) {
		RigidBody b = layout.add(g).movable().rotatable();
		bodies.add(b);
		gap.include(b);
		inside.include(b);
		return b;
	}

	void press(double x, double y) {
		Geometry p = Canvas.GF.createPoint(new Coordinate(x, y));
		for (RigidBody b : bodies) {
			if (b.geometry().distance(p) < 3) {
				held = b.pinned(true);
				grabX = b.x().get() - x;
				grabY = b.y().get() - y;
				return;
			}
		}
		line = new ArrayList<>(List.of(new Coordinate(x, y)));
	}

	void drag(double x, double y) {
		Coordinate p = new Coordinate(x, y);
		if (held != null) {
			held.at(x + grabX, y + grabY);
		} else if (line != null && p.distance(line.get(line.size() - 1)) > 8) {
			line.add(p);
		}
	}

	void release() {
		if (held != null) {
			held.pinned(false);
			held = null;
		}
		if (line != null && line.size() > 1) {
			add(Canvas.GF.createLineString(line.toArray(new Coordinate[0])).buffer(5, 4));
		}
		line = null;
	}

	/** One animation frame. A few iterations suffice, as each frame starts from the last. */
	void tick() {
		solver.step(6);
		repaint();
	}

	@Override
	protected void paintComponent(Graphics graphics) {
		super.paintComponent(graphics);
		Graphics2D g = (Graphics2D) graphics;
		g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
		ShapeWriter w = new ShapeWriter();
		for (int i = 0; i < bodies.size(); i++) {
			java.awt.Shape s = w.toShape(bodies.get(i).geometry());
			g.setColor(bodies.get(i) == held ? new Color(0xFF7A59) : Canvas.palette((i * 0.37) % 1));
			g.fill(s);
			g.setColor(Canvas.INK);
			g.draw(s);
		}
		if (line != null && line.size() > 1) {
			g.setStroke(new BasicStroke(10, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
			g.draw(w.toShape(Canvas.GF.createLineString(line.toArray(new Coordinate[0]))));
		}
	}

	Solver.Result result() {
		return solver.result();
	}

	public static void main(String[] args) {
		SwingUtilities.invokeLater(() -> {
			Playground p = new Playground();
			JFrame f = new JFrame("Minkowski penalties");
			f.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
			f.add(p);
			f.pack();
			f.setVisible(true);
			new Timer(16, e -> p.tick()).start();
		});
	}
}
