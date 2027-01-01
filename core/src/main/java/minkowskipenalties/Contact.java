package minkowskipenalties;

/**
 * The value of a penetration depth together with its derivative.
 *
 * <p>The nearest point of the boundary of C = P - Q is c = p - q, with p on the boundary of P and q
 * on the boundary of Q. It is either a vertex of one minus a point on an edge of the other, or a
 * crossing of two such segments. So the derivative touches at most two edge/vertex pairs, however
 * complicated C is. This is the dependency tracking of paper §4.1.
 */
final class Contact {

	/** Signed distance from the origin to the boundary of C; negative when P and Q overlap. */
	double phi;
	/** True if phi is not a translation distance but a protrusion; see {@link PenetrationDepth}. */
	boolean protrusion;
	int count;
	/** Vertex indices (in the source shapes) of the touching edges; equal for a vertex. */
	final int[] p0 = new int[2], p1 = new int[2], q0 = new int[2], q1 = new int[2];
	/** Position along those edges. */
	final double[] pt = new double[2], qt = new double[2];
	/** Gradient of phi with respect to the touching point of P; that of Q is its negative. */
	final double[] gx = new double[2], gy = new double[2];

	Contact(double phi) {
		this.phi = phi;
	}

	void add(int p0, int p1, double pt, int q0, int q1, double qt, double gx, double gy) {
		int k = count++;
		this.p0[k] = p0;
		this.p1[k] = p1;
		this.pt[k] = pt;
		this.q0[k] = q0;
		this.q1[k] = q1;
		this.qt[k] = qt;
		this.gx[k] = gx;
		this.gy[k] = gy;
	}

	void scale(double s) {
		phi *= s;
		for (int k = 0; k < count; k++) {
			gx[k] *= s;
			gy[k] *= s;
		}
	}
}
