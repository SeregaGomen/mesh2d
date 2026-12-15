use indicatif::{ProgressBar, ProgressStyle};
use crate::mesh::{Edge, Point};

pub struct BoundaryData {
    f: fn(Point) -> f64,
    x0: Point,
    dx: Point,
    n: (usize, usize),
    val: Vec<f64>,
    point_idx: Vec<Option<usize>>, // ребро сітки -> індекс точки
    node_idx: Vec<Option<usize>>,  // вузол сітки -> індекс точки
    pts: Vec<Point>,
    segs: Vec<Edge>,
}

impl BoundaryData {
    pub fn new(f: fn(Point) -> f64, x0: Point, dx: Point, n: (usize, usize)) -> Self {
        Self{ f, x0, dx, n, val: Vec::new(), point_idx: Vec::new(), node_idx: Vec::new(), pts: Vec::new(), segs: Vec::new() }
    }
    /// Якщо границя проходить точно через вузол сітки, усі ребра, що в ньому
    /// сходяться, мають давати одну й ту саму точку.
    fn node_point(&mut self, i: usize, j: usize) -> usize {
        let n = j * (self.n.0 + 1) + i;
        if let Some(k) = self.node_idx[n] {
            return k;
        }
        self.pts.push(Point::new(self.x0.x + i as f64 * self.dx.x, self.x0.y + j as f64 * self.dx.y));
        let k = self.pts.len() - 1;
        self.node_idx[n] = Some(k);
        k
    }

    /// Індекс точки перетину на ребрі `id`; точка створюється при першому зверненні,
    /// тож дві сусідні комірки отримують один і той самий індекс.
    fn get_point(&mut self, id: usize) -> usize {
        if let Some(k) = self.point_idx[id] {
            return k;
        }
        let typ = id & 1;
        let n = id >> 1;
        let (i, j) = (n % (self.n.0 + 1), n / (self.n.0 + 1));
        let (i2, j2) = if typ == 0 { (i + 1, j) } else { (i, j + 1) };
        let a = (self.x0.x + i as f64 * self.dx.x, self.x0.y + j as f64 * self.dx.y );
        let b = (self.x0.x + i2 as f64 * self.dx.x, self.x0.y + j2 as f64 * self.dx.y );
        let fa = self.val[j * (self.n.0 + 1) + i];

        // уточнення за допомогою бісекції за справжньою f
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for _ in 0..50 {
            let m = 0.5 * (lo + hi);
            let fm = (self.f)(Point::new(a.0 + (b.0 - a.0) * m, a.1 + (b.1 - a.1) * m));
            if (fm > 0.0) == (fa > 0.0) {
                lo = m;
            } else {
                hi = m;
            }
        }
        let t = 0.5 * (lo + hi);

        let k = if t < crate::mesh::TOLERANCE {
            self.node_point(i, j)
        } else if t > 1.0 - crate::mesh::TOLERANCE {
            self.node_point(i2, j2)
        } else {
            self.pts.push(Point::new(a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t ));
            self.pts.len() - 1
        };
        self.point_idx[id] = Some(k);
        k
    }

    fn add_seg(&mut self, s: usize, e: usize) {
        let a = self.get_point(s);
        let b = self.get_point(e);
        if a != b {
            self.segs.push((a, b)); // відрізки нульової довжини відкидаємо
        }
    }
    pub fn create_boundary(&mut self) -> (Vec<Point>, Vec<Edge>) {
        self.point_idx = vec![None; 2 * (self.n.0 + 1) * (self.n.1 + 1)];
        self.node_idx = vec![None; (self.n.0 + 1) * (self.n.1 + 1)];

        // значення f у вузлах сітки
        self.val = vec![0.0; (self.n.0 + 1) * (self.n.1 + 1)];
        for j in 0..=self.n.1 {
            for i in 0..=self.n.0 {
                self.val[j * (self.n.0 + 1) + i] = (self.f)(Point::new(self.x0.x + i as f64 * self.dx.x, self.x0.y + j as f64 * self.dx.y));
            }
        }


        // Нумерація ребер: горизонтальне (i, j)-(i+1, j) — парне, вертикальне (i, j)-(i, j+1) — непарне.
        let nx = self.n.0 + 1;
        let h_id = |i: usize, j: usize| 2 * (j * nx + i);
        let v_id = |i: usize, j: usize| 2 * (j * nx + i) + 1;

        let pb = ProgressBar::new(self.n.1 as u64);
        pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.cyan} [{elapsed_precise}] [{bar:30.cyan/blue}] {pos}/{len} ({eta}) Find boundary | {msg}",
            )
                .unwrap()
                .progress_chars("█▓░"),
        );
        pb.set_message("Searching for boundary segments...");


        for j in 0..self.n.1 {
            for i in 0..self.n.0 {
                // кути проти годинникової стрілки: LB, RB, RT, LT
                let c = [
                    self.val[j * (self.n.0 + 1) + i] > 0.0,
                    self.val[j * (self.n.0 + 1) + i + 1] > 0.0,
                    self.val[(j + 1) * (self.n.0 + 1) + i + 1] > 0.0,
                    self.val[(j + 1) * (self.n.0 + 1) + i] > 0.0,
                ];
                // ребро k з'єднує кути k і k+1 (знизу, справа, зверху, зліва)
                let eid = [h_id(i, j), v_id(i + 1, j), h_id(i, j + 1), v_id(i, j)];

                // (ребро, чи є це «виходом» із внутрішності при обході комірки проти год. стрілки)
                let mut cr = [(0usize, false); 4];
                let mut m = 0;
                for k in 0..4 {
                    if c[k] != c[(k + 1) % 4] {
                        cr[m] = (eid[k], c[k]);
                        m += 1;
                    }
                }

                if m == 2 {
                    // Один вихід і один вхід: відрізок від виходу до входу
                    // (тоді область лишається ліворуч).
                    let (s, e) = if cr[0].1 { (cr[0].0, cr[1].0) } else { (cr[1].0, cr[0].0) };
                    self.add_seg(s, e);
                } else if m == 4 {
                    // Сідлова комірка: неоднозначність розв'язуємо за значенням у центрі.
                    let center = 0.25
                        * (self.val[j * (self.n.0 + 1) + i]
                        + self.val[j * (self.n.0 + 1) + i + 1]
                        + self.val[(j + 1) * (self.n.0 + 1) + i + 1]
                        + self.val[(j + 1) * (self.n.0 + 1) + i]);
                    let center_in = center > 0.0;
                    for q in 0..4 {
                        if !cr[q].1 {
                            continue;
                        }
                        let partner = if center_in { cr[(q + 1) % 4].0 } else { cr[(q + 3) % 4].0 };
                        self.add_seg(cr[q].0, partner);
                    }
                }
            }
            pb.inc(1);
            pb.set_message(format!("segments found: {}", self.segs.len()));
        }

        // Прибираємо точки, що не ввійшли в жоден відрізок, і перенумеровуємо індекси.
        let mut used = vec![false; self.pts.len()];
        for s in &self.segs {
            used[s.0] = true;
            used[s.1] = true;
        }
        let mut remap = vec![usize::MAX; self.pts.len()];
        let mut pts = Vec::new();
        for (i, p) in self.pts.iter().enumerate() {
            if used[i] {
                remap[i] = pts.len();
                pts.push(*p);
            }
        }
        pb.finish_with_message(format!("Done: boundary segments - {}", self.segs.len()));
        (pts, self.segs.iter().map(|s| (remap[s.0], remap[s.1])).collect())
    }
}
