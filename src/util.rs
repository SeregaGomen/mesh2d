use crate::mesh::{Edge, Point};

#[allow(dead_code)]
pub fn center(segment: &(Point, Point)) -> Point {
    Point::new((segment.0.x + segment.1.x) / 2.0, (segment.0.y + segment.1.y) / 2.0)
}

#[allow(dead_code)]
pub fn length(segment: &(Point, Point)) -> f64 {
    (segment.1.x - segment.0.x).hypot(segment.1.y - segment.0.y)
    //((segment.1.x - segment.0.x).powi(2) + (segment.1.y - segment.0.y).powi(2)).sqrt()
}

#[allow(dead_code)]
pub fn vector(segment: &(Point, Point)) -> Point {
    Point::new(segment.1.x - segment.0.x, segment.1.y - segment.0.y)
}

#[allow(dead_code)]
pub fn orthogonal(segment: &(Point, Point), scale: f64) -> (Point, Point) {
    let center = center(segment);
    let vector = vector(segment);
    // Нормальный вектор
    let n = Point::new(-vector.y, vector.x);
    // Масштабирование длины
    let len = length(segment) / (n.x * n.x + n.y * n.y).sqrt() * scale;
    (
        Point::new(center.x + n.x * len, center.y + n.y * len),
        Point::new(center.x - n.x * len, center.y - n.y * len)
    )
}

#[allow(dead_code)]
pub fn distance(segment: &(Point, Point), point: &Point) -> f64 {
    let v = Point::new(segment.1.x - segment.0.x, segment.1.y - segment.0.y);
    let w = Point::new(point.x - segment.0.x, point.y - segment.0.y);
    let c1 = v.x * w.x + v.y * w.y;
    if c1 <= 0.0 {
        return ((point.x - segment.0.x).powi(2) + (point.y - segment.0.y).powi(2)).sqrt();
    }
    let c2 = v.x * v.x + v.y * v.y;
    if c2 <= c1 {
        return ((point.x - segment.1.x).powi(2) + (point.y - segment.1.y).powi(2)).sqrt();
    }
    let b = c1 / c2;
    let proj = Point::new(segment.0.x + b * v.x, segment.0.y + b * v.y);
    ((point.x - proj.x).powi(2) + (point.y - proj.y).powi(2)).sqrt()
}

#[allow(dead_code)]
pub fn minimum_angle(a: &Point, b: &Point, c: &Point) -> f64 {
    fn angle(a: &Point, b: &Point, c: &Point) -> f64 {
        let (bax, bay) = (a.x - b.x, a.y - b.y);
        let (bcx, bcy) = (c.x - b.x, c.y - b.y);
        let dot = bax * bcx + bay * bcy;
        let cross = bax * bcy - bay * bcx;
        cross.abs().atan2(dot).to_degrees()
    }
    let (angle_a, angle_b, angle_c) = (angle(b, a, c), angle(a, b, c), angle(a, c, b));
    angle_a.min(angle_b).min(angle_c)
}


#[allow(dead_code)]
pub fn cross(a: &Point, b: &Point, c: &Point) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

#[allow(dead_code)]
pub fn triangle_area(a: &Point, b: &Point, c: &Point) -> f64 {
    cross(a, b, c).abs() / 2.0
}

fn point_on_segment(p: &Point, a: &Point, b: &Point) -> bool {
    (a.x.min(b.x) - 1e6 <= p.x && p.x <= a.x.max(b.x) + 1e6) &&
        (a.y.min(b.y) - 1e6 <= p.y && p.y <= a.y.max(b.y) + 1e6)
}

fn orientation(a: &Point, b: &Point, c: &Point) -> i8 {
    let value = cross(&a, &b, &c);
    if value.abs() < 1e-6 {
        return -1;
    }
    if value > 0.0 { 1 } else { -1 }
}

#[allow(dead_code)]
pub fn segments_intersect(a: &Point, b: &Point, c: &Point, d: &Point) -> bool {
    let (o1, o2) = (orientation(a, b, c), orientation(a, b, d));
    let (o3, o4) = (orientation(c, d, a), orientation(c, d, b));
    if o1 != o2 && o3 != o4 {
        return true;
    }
    if o1 != o2 && o3 != o4 {
        return true;
    }
    if o1 == 0 && point_on_segment(c, a, b) {
        return true;
    }
    if o2 == 0 && point_on_segment(d, a, b) {
        return true;
    }
    if o3 == 0 && point_on_segment(a, c, d) {
        return true;
    }
    if o4 == 0 && point_on_segment(b, c, d) {
        return true;
    }
    false
}

// Точка p у замкненому трикутнику abc (abc проти годинникової стрілки)
pub fn in_closed_triangle(p: &Point, a: &Point, b: &Point, c: &Point) -> bool {
    let tol = -1.0e-10;
    cross(a, b, p) >= tol && cross(b, c, p) >= tol && cross(c, a, p) >= tol
//   -cross(a, b, p) >= tol && -cross(b, c, p) >= tol && -cross(c, a, p) >= tol
}

// Власне (внутрішнє) перетинання відрізків ab і cd
pub fn proper_cross(a: &Point, b: &Point, c: &Point, d: &Point) -> bool {
    let tol = 1e-12;
    let (d1, d2) = (cross(a, b, c), cross(a, b, d));
    let (d3, d4) = (cross(c, d, a), cross(c, d, b));
    ((d1 > tol && d2 < -tol) || (d1 < -tol && d2 > tol)) &&
        ((d3 > tol && d4 < -tol) || (d3 < -tol && d4 > tol))
}

// Якість трикутника: 1 — рівносторонній, 0 — вироджений
pub fn quality(a: &Point, b: &Point, c: &Point) -> f64 {
    let d = 0.5 * cross(a, b, c);
    let s = length(&(*a, *b)).powi(2) + length(&(*b, *c)).powi(2) + length(&(*c, *a)).powi(2);
    if s > 0.0 { 4.0 * 3.0_f64.sqrt() * d / s } else { 0.0 }
}

#[allow(dead_code)]
pub fn check_edge(a: &Edge, b: &Edge) -> bool {
    if (a.0 == b.0 && a.1 == b.1) || (a.0 == b.1 && a.1 == b.0) {
        return true;
    }
    false
}

// Поиск нуля R-функции на заданном отрезке
#[allow(dead_code)]
pub fn bisection(f: fn(Point) -> f64, seg: &(Point, Point), max_iter: usize, tol: f64) -> Result<Point, String> {
    let (mut p0, mut p1) = (seg.0, seg.1);
    let in0 = f(p0) >= 0.0;
    if in0 == (f(p1) >= 0.0) {
        return Err(format!(
            "Error finding the root between nodes {:?} and {:?}",
            seg.0, seg.1
        ));
    }
    for _ in 0..max_iter {
        let c = Point::new((p0.x + p1.x) / 2.0, (p0.y + p1.y) / 2.0);
        let fc = f(c);
        // длина текущего интервала
        if fc.abs() < tol || length(&(p0, p1)) < tol {
            return Ok(c);
        }
        if (fc >= 0.0) == in0 {
            p0 = c;
        } else {
            p1 = c;
        }
    }
    Ok(Point::new((p0.x + p1.x) / 2.0, (p0.y + p1.y) / 2.0))
}
