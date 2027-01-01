package minkowskipenalties;

/** A differentiable number, recorded on a {@link Tape}. */
public final class Var {

	final Tape tape;
	final int id;
	final double v;

	Var(Tape tape, int id, double v) {
		this.tape = tape;
		this.id = id;
		this.v = v;
	}

	public double value() {
		return v;
	}

	public Var add(Var o) {
		return tape.op(v + o.v, this, 1, o, 1);
	}

	public Var add(double c) {
		return tape.op(v + c, this, 1);
	}

	public Var sub(Var o) {
		return tape.op(v - o.v, this, 1, o, -1);
	}

	public Var sub(double c) {
		return tape.op(v - c, this, 1);
	}

	public Var mul(Var o) {
		return tape.op(v * o.v, this, o.v, o, v);
	}

	public Var mul(double c) {
		return tape.op(v * c, this, c);
	}

	public Var div(Var o) {
		return tape.op(v / o.v, this, 1 / o.v, o, -v / (o.v * o.v));
	}

	public Var div(double c) {
		return mul(1 / c);
	}

	public Var neg() {
		return tape.op(-v, this, -1);
	}

	public Var square() {
		return tape.op(v * v, this, 2 * v);
	}

	/** Square root, with derivative zero (rather than infinite) at zero. */
	public Var sqrt() {
		double r = Math.sqrt(v);
		return tape.op(r, this, r > 0 ? 0.5 / r : 0);
	}

	public Var exp() {
		double r = Math.exp(v);
		return tape.op(r, this, r);
	}

	public Var log() {
		return tape.op(Math.log(v), this, 1 / v);
	}

	public Var sin() {
		return tape.op(Math.sin(v), this, Math.cos(v));
	}

	public Var cos() {
		return tape.op(Math.cos(v), this, -Math.sin(v));
	}

	public Var pow(double p) {
		return tape.op(Math.pow(v, p), this, p * Math.pow(v, p - 1));
	}

	public Var abs() {
		return v < 0 ? neg() : this;
	}

	public Var max(double c) {
		return v >= c ? this : tape.constant(c);
	}

	public Var min(double c) {
		return v <= c ? this : tape.constant(c);
	}

	public Var max(Var o) {
		return v >= o.v ? this : o;
	}

	public Var min(Var o) {
		return v <= o.v ? this : o;
	}
}
