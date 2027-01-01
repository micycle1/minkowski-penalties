package minkowskipenalties;

import org.locationtech.jts.algorithm.CGAlgorithmsDD;

import java.util.Arrays;

/**
 * Flat-array boundary representation of a point set, prepared for convolution. Every ring is
 * oriented so that the region lies to the left of its edges. Following §3.3.1 of the paper, an open
 * curve becomes a ring that runs out and back along itself, and a complement is the same region with
 * its rings reversed.
 */
final class Region {

	static final double ANGLE_TOL = 1e-10;

	final int n;
	final double[] x, y;
	final int[] next, prev;
	/** Index of each vertex in the originating {@link Shape}. */
	final int[] src;
	/** Return-leg copies in the ring of an open curve: needed by convolution, redundant elsewhere. */
	final boolean[] twinEdge, twinVertex;
	/** One vertex per ring. */
	final int[] ringRep;
	/** Unit direction of the edge leaving each vertex (zero for an isolated point). */
	final double[] ux, uy;
	final boolean[] convexCorner;
	final boolean complement;
	/** A single bounded convex ring (or segment, or point). */
	final boolean convex;
	final double minX, minY, maxX, maxY;

	Region(Shape shape, double[] xy, boolean complement) {
		this.complement = complement;
		int cap = 0;
		for (Shape.Loop l : shape.loops) {
			cap += l.kind() == Shape.Kind.PATH ? Math.max(1, 2 * l.idx().length - 2) : l.idx().length;
		}
		double[] px = new double[cap], py = new double[cap];
		int[] nx = new int[cap], pv = new int[cap], sr = new int[cap];
		boolean[] te = new boolean[cap], tv = new boolean[cap];
		int[] reps = new int[shape.loops.length];

		double x0 = Double.POSITIVE_INFINITY, y0 = x0, x1 = -x0, y1 = -x0;
		for (int i = 0; i < xy.length; i += 2) {
			x0 = Math.min(x0, xy[i]);
			x1 = Math.max(x1, xy[i]);
			y0 = Math.min(y0, xy[i + 1]);
			y1 = Math.max(y1, xy[i + 1]);
		}
		double dupTol = 1e-11 * Math.max(x1 - x0, y1 - y0);
		int m = 0, r = 0;
		int[] tmp = new int[xy.length / 2 + 1];
		for (Shape.Loop l : shape.loops) {
			// drop coincident neighbours: they have no direction, and carry no information
			int k = 0;
			for (int id : l.idx()) {
				if (k == 0 || !same(xy, tmp[k - 1], id, dupTol)) {
					tmp[k++] = id;
				}
			}
			boolean path = l.kind() == Shape.Kind.PATH;
			while (!path && k > 1 && same(xy, tmp[k - 1], tmp[0], dupTol)) {
				k--;
			}
			if (!path && k > 2) {
				double a = 0;
				for (int i = 0, j = k - 1; i < k; j = i++) {
					a += (xy[2 * tmp[j]] - x0) * (xy[2 * tmp[i] + 1] - y0) - (xy[2 * tmp[i]] - x0) * (xy[2 * tmp[j] + 1] - y0);
				}
				boolean wantCcw = (l.kind() == Shape.Kind.SHELL) != complement;
				if ((a > 0) != wantCcw) {
					for (int i = 0, j = k - 1; i < j; i++, j--) {
						int t = tmp[i];
						tmp[i] = tmp[j];
						tmp[j] = t;
					}
				}
			}
			int start = m;
			int len = path && k > 1 ? 2 * k - 2 : k;
			for (int i = 0; i < len; i++) {
				int id = tmp[i < k ? i : 2 * k - 2 - i];
				px[m] = xy[2 * id];
				py[m] = xy[2 * id + 1];
				sr[m] = id;
				nx[m] = start + (i + 1) % len;
				pv[m] = start + (i + len - 1) % len;
				te[m] = path && k > 1 && i >= k - 1;
				tv[m] = path && k > 1 && i >= k;
				m++;
			}
			reps[r++] = start;
		}
		n = m;
		x = Arrays.copyOf(px, m);
		y = Arrays.copyOf(py, m);
		next = nx;
		prev = pv;
		src = sr;
		twinEdge = te;
		twinVertex = tv;
		ringRep = reps;
		minX = x0;
		minY = y0;
		maxX = x1;
		maxY = y1;

		ux = new double[m];
		uy = new double[m];
		for (int i = 0; i < m; i++) {
			double dx = x[next[i]] - x[i], dy = y[next[i]] - y[i];
			double d = Math.sqrt(dx * dx + dy * dy);
			if (d > 0) {
				ux[i] = dx / d;
				uy[i] = dy / d;
			}
		}
		convexCorner = new boolean[m];
		boolean allConvex = !complement && shape.loops.length == 1;
		double turning = 0;
		for (int i = 0; i < m; i++) {
			int p = prev[i];
			double cross = ux[p] * uy[i] - uy[p] * ux[i];
			convexCorner[i] = cross >= -ANGLE_TOL;
			allConvex &= convexCorner[i];
			turning += Math.atan2(Math.abs(cross), ux[p] * ux[i] + uy[p] * uy[i]);
		}
		// total turning of 2*pi excludes pentagram-like rings whose corners all turn left
		convex = allConvex && turning < 2 * Math.PI + 1e-3;
	}

	private static boolean same(double[] xy, int a, int b, double tol) {
		return Math.abs(xy[2 * a] - xy[2 * b]) <= tol && Math.abs(xy[2 * a + 1] - xy[2 * b + 1]) <= tol;
	}

	boolean isPoint() {
		return n == 1;
	}

	/** Even-odd membership test, flipped for complements. */
	boolean contains(double px, double py) {
		boolean in = complement;
		if (px >= minX && px <= maxX && py >= minY && py <= maxY) {
			for (int i = 0; i < n; i++) {
				int j = next[i];
				if ((y[i] > py) != (y[j] > py)) {
					// lower endpoint first, so that an open curve's two legs cancel exactly
					int a = y[i] < y[j] ? i : j, b = a == i ? j : i;
					if (px < x[a] + (py - y[a]) / (y[b] - y[a]) * (x[b] - x[a])) {
						in = !in;
					}
				}
			}
		}
		return in;
	}

	/** Do this region and {@code q + (dx,dy)} share a point? Touching counts. */
	boolean overlaps(Region q, double dx, double dy) {
		if (q.complement) {
			throw new IllegalArgumentException("only the first operand may be a complement");
		}
		if (q.minX + dx > maxX || q.maxX + dx < minX || q.minY + dy > maxY || q.maxY + dy < minY) {
			return complement;
		}
		// If no boundaries cross, the sets meet iff a whole ring of one lies in the other. Testing
		// these first is cheap and usually settles deep overlaps.
		for (int r : q.ringRep) {
			if (contains(q.x[r] + dx, q.y[r] + dy)) {
				return true;
			}
		}
		for (int r : ringRep) {
			if (q.contains(x[r] - dx, y[r] - dy)) {
				return true;
			}
		}
		for (int j = 0; j < q.n; j++) {
			int j2 = q.next[j];
			if (j2 == j || q.twinEdge[j]) {
				continue;
			}
			double ax = q.x[j] + dx, ay = q.y[j] + dy, bx = q.x[j2] + dx, by = q.y[j2] + dy;
			double lx = Math.min(ax, bx), hx = Math.max(ax, bx), ly = Math.min(ay, by), hy = Math.max(ay, by);
			if (lx > maxX || hx < minX || ly > maxY || hy < minY) {
				continue;
			}
			for (int i = 0; i < n; i++) {
				if (twinEdge[i]) {
					continue;
				}
				double cx = x[i], cy = y[i], ex = x[next[i]], ey = y[next[i]];
				if ((cx < lx && ex < lx) || (cx > hx && ex > hx) || (cy < ly && ey < ly) || (cy > hy && ey > hy)) {
					continue;
				}
				int o1 = CGAlgorithmsDD.orientationIndex(ax, ay, bx, by, cx, cy);
				int o2 = CGAlgorithmsDD.orientationIndex(ax, ay, bx, by, ex, ey);
				if (o1 * o2 > 0) {
					continue;
				}
				int o3 = CGAlgorithmsDD.orientationIndex(cx, cy, ex, ey, ax, ay);
				int o4 = CGAlgorithmsDD.orientationIndex(cx, cy, ex, ey, bx, by);
				if (o3 * o4 <= 0) {
					return true;
				}
			}
		}
		return false;
	}
}
