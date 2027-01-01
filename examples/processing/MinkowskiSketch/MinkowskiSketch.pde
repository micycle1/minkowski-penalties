// Needs two jars in this sketch's "code" folder:
//   core/target/minkowski-penalties-0.1.0.jar
//   jts-core-1.20.0.jar
//
// Shapes start in a heap and sort themselves out. The mouse is a disk they avoid.

import minkowskipenalties.*;
import java.util.*;

Layout layout = new Layout();
List<RigidBody> bodies = new ArrayList<RigidBody>();
RigidBody mouse;
Constraint gap;
Solver solver;

void setup() {
  size(800, 800);
  for (int i = 0; i < 120; i++) {
    float r = random(12, 34);
    Shape s;
    switch (i % 4) {
      case 0: s = Shape.circle(r * 0.8); break;                      // exact circle
      case 1: s = Shape.regularPolygon(3 + i % 5, r); break;
      case 2: s = Shape.capsule(r * 2, 5); break;                    // exact capsule
      default: s = star(5, r, r * 0.45);
    }
    bodies.add(layout.add(s, width / 2 + randomGaussian() * 30, height / 2 + randomGaussian() * 30)
      .movable().rotatable());
  }
  mouse = layout.add(Shape.circle(70), -500, -500);
  RigidBody dish = layout.add(Shape.circle(380), width / 2, height / 2);

  gap = layout.disjoint(bodies);
  layout.disjoint(Arrays.asList(mouse), bodies).padding(6);
  layout.contains(dish, bodies);
  solver = layout.solver();
}

void draw() {
  background(253, 248, 232);
  mouse.at(mouseX, mouseY);
  gap.padding(5 + 3 * sin(frameCount * 0.02));  // breathe
  solver.step(5);                                // a few iterations per frame

  colorMode(HSB, 1);
  stroke(0.7, 0.4, 0.15);
  for (int i = 0; i < bodies.size(); i++) {
    fill(0.45 + 0.35 * i / bodies.size(), 0.65, 0.9);
    drawGeometry(bodies.get(i).geometry());
  }
  colorMode(RGB, 255);
}

Shape star(int n, float outer, float inner) {
  double[] xy = new double[4 * n];
  for (int i = 0; i < 2 * n; i++) {
    float r = i % 2 == 0 ? outer : inner;
    xy[2 * i] = r * cos(PI * i / n);
    xy[2 * i + 1] = r * sin(PI * i / n);
  }
  return Shape.polygon(xy);
}

void drawGeometry(org.locationtech.jts.geom.Geometry g) {
  beginShape();
  for (org.locationtech.jts.geom.Coordinate c : g.getCoordinates()) {
    vertex((float) c.x, (float) c.y);
  }
  endShape(CLOSE);
}
