use std::collections::HashSet;
use std::time::Duration;
use indicatif::{ProgressBar, ProgressStyle};
use crate::boundary::BoundaryData;
//use crate::draw::GifRecorder;
use crate::util;

#[derive(Debug, Clone, Copy)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
}


pub type Edge = (usize, usize);
pub type Triangle = (usize, usize, usize);

const MAX_ITER: usize = 100000;
pub const TOLERANCE: f64 = 1e-9;



pub struct Mesh {
    h: f64,
    factor: f64,
    case: (Point, Point),
    f: fn(Point) -> f64,
    pub front: Vec<Edge>,
    pub pts: Vec<Point>,
    pub bdry: Vec<Edge>,
    pub tris: Vec<Triangle>,
    pub adj: Vec<[Option<usize>; 3]>,
}

impl Mesh {
    pub fn new(f: fn(Point) -> f64, case: (Point, Point), factor: f64) -> Self {
        Self {
            h: 0.0,
            factor,
            case,
            f,
            front: Vec::new(),
            pts: Vec::new(),
            bdry: Vec::new(),
            tris: Vec::new(),
            adj: Vec::new(),
        }
    }
    pub fn create(&mut self) -> Result<(), String> {
        self.create_boundary();
        self.create_mesh()?;
        self.create_neighbours()
    }
    pub fn create_boundary(&mut self) {
        let n = (50, 50);
        let (x0, x1) = (self.case.0, self.case.1);
        let dx = Point::new((x1.x - x0.x) / n.0 as f64, (x1.y - x0.y) / n.1 as f64);
        let mut data = BoundaryData::new(self.f, x0, dx, n);
        (self.pts, self.bdry) = data.create_boundary();
        self.remove_degenerate_boundary(0.1);
        self.split_bdry_at_corners(self.factor);
        self.optimize_boundary(self.factor);


        if !self.bdry.is_empty() {
            let total_len: f64 = self
                .bdry
                .iter()
                .map(|&(a, b)| {
                    let (pa, pb) = (self.pts[a], self.pts[b]);
                    (pb.x - pa.x).hypot(pb.y - pa.y)
                })
                .sum();
            self.h = 0.5 * total_len / self.bdry.len() as f64;
        }
    }

    /// Глибина границі вздовж нормалі до сегмента (a, b), проведеної з точки
    /// Q(s) = a + s*(b - a). Повертає (відстань, точка перетину з границею).
    /// Шукається найближчий корінь f вздовж ±нормалі на відстані до |b - a|.
    fn boundary_depth(f: fn(Point) -> f64, a: Point, b: Point, s: f64) -> Option<(f64, Point)> {
        const STEPS: usize = 32;
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let len = dx.hypot(dy);
        let (nx, ny) = (-dy / len, dx / len);
        let q = Point::new(a.x + s * dx, a.y + s * dy);
        let fq = f(q);
        if fq.abs() < TOLERANCE {
            return Some((0.0, q)); // сама точка вже на границі
        }
        let at = |t: f64| Point::new(q.x + t * nx, q.y + t * ny);

        let mut best: Option<(f64, Point)> = None;
        for dir in [1.0, -1.0] {
            let mut prev = 0.0;
            for k in 1..=STEPS {
                let t = dir * len * k as f64 / STEPS as f64;
                if f(at(t)) * fq <= 0.0 {
                    // корінь у [prev, t]: бісекція
                    let (mut lo, mut hi) = (prev, t);
                    for _ in 0..60 {
                        let m = 0.5 * (lo + hi);
                        if f(at(m)) * fq > 0.0 {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    let root = 0.5 * (lo + hi);
                    if best.map_or(true, |(d, _)| root.abs() < d) {
                        best = Some((root.abs(), at(root)));
                    }
                    break;
                }
                prev = t;
            }
        }
        best
    }

    /// Шукає особливі точки (кути) на граничних сегментах і ділить сегменти
    /// по цих точках. Повертає кількість доданих особливих точок.
    /// Викликати слід після побудови bdry і до формування front/tris.
    pub fn split_bdry_at_corners(&mut self, min_dist: f64) -> usize {
        let f = self.f;
        let gr = (5f64.sqrt() - 1.0) / 2.0;
        let depth = |pa: Point, pb: Point, s: f64| {
            Self::boundary_depth(f, pa, pb, s).map_or(0.0, |(d, _)| d)
        };

        let old = std::mem::take(&mut self.bdry);
        let mut result: Vec<Edge> = Vec::with_capacity(old.len());
        let mut splits = 0;
        let mut iters = 0;

        for (a0, b0) in old {
            // стек зберігає порядок обходу: (a,k) виймається раніше за (k,b)
            let mut stack = vec![(a0, b0)];
            while let Some((a, b)) = stack.pop() {
                iters += 1;
                let (pa, pb) = (self.pts[a], self.pts[b]);
                let len = (pb.x - pa.x).hypot(pb.y - pa.y);
                if iters > MAX_ITER || len < 2.0 * TOLERANCE {
                    result.push((a, b));
                    continue;
                }

                // 1. нормаль із середини сегмента
                if depth(pa, pb, 0.5) <= min_dist {
                    result.push((a, b));
                    continue;
                }

                // 2. зсуваємо нормаль уздовж сегмента, максимізуючи глибину
                let (mut lo, mut hi) = (0.0, 1.0);
                let mut c = hi - gr * (hi - lo);
                let mut d = lo + gr * (hi - lo);
                let (mut fc, mut fd) = (depth(pa, pb, c), depth(pa, pb, d));
                while hi - lo > 1e-12 {
                    if fc > fd {
                        hi = d;
                        d = c;
                        fd = fc;
                        c = hi - gr * (hi - lo);
                        fc = depth(pa, pb, c);
                    } else {
                        lo = c;
                        c = d;
                        fc = fd;
                        d = lo + gr * (hi - lo);
                        fd = depth(pa, pb, d);
                    }
                }

                // 3. особлива точка на границі
                let Some((_, p)) = Self::boundary_depth(f, pa, pb, 0.5 * (lo + hi)) else {
                    result.push((a, b));
                    continue;
                };
                let eps = 1e-6 * len;
                let near = |q: Point| (p.x - q.x).hypot(p.y - q.y) < eps;
                if near(pa) || near(pb) {
                    result.push((a, b));
                    continue;
                }

                // 4. ділимо сегмент по особливій точці
                let k = self.pts.len();
                self.pts.push(p);
                splits += 1;
                stack.push((k, b));
                stack.push((a, k));
            }
        }

        self.bdry = result;
        splits
    }


    #[allow(dead_code)]
    pub fn optimize_boundary(&mut self, factor: f64) {
        let mut total_splits = 0;

        let pb = ProgressBar::new_spinner();
        pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.cyan} [{elapsed_precise}] Optimize boundary - pass {pos} | {msg}",
            )
                .unwrap()
                .tick_strings(&["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"]),
        );
        pb.enable_steady_tick(Duration::from_millis(80));
        pb.set_message(format!("Optimize boundary (segments: {})...", self.bdry.len()));

        loop {
            let mut splits_in_pass = 0;
            for i in 0..self.bdry.len() {
                splits_in_pass += self.split(i, factor);
            }
            if splits_in_pass == 0 {
                break;
            }
            total_splits += splits_in_pass;
            pb.inc(1);
            pb.set_message(format!(
                "split per pass: {splits_in_pass}, total segments: {}",
                self.bdry.len()
            ));
        }

        pb.finish_with_message(format!(
            "Done: split segments — {total_splits}, length of the boundary — {}",
            self.bdry.len()
        ));
    }

    /// Вилучає вироджені граничні сегменти (довжина < TOLERANCE) та зайві вузли.
    /// Повертає кількість вилучених граничних сегментів.
    pub fn remove_degenerate_boundary(&mut self, eps: f64) -> usize {
        fn find(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        }

        let n = self.pts.len();
        let mut parent: Vec<usize> = (0..n).collect();
        let mut merged = false;

        // 1. Зливаємо кінці вироджених граничних сегментів.
        for &(a, b) in &self.bdry {
            let (pa, pb) = (self.pts[a], self.pts[b]);
            if (pa.x - pb.x).hypot(pa.y - pb.y) < eps {
                let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
                if ra != rb {
                    // представником лишається вузол із меншим індексом
                    parent[ra.max(rb)] = ra.min(rb);
                    merged = true;
                }
            }
        }
        if !merged {
            return 0;
        }
        let rep: Vec<usize> = (0..n).map(|i| find(&mut parent, i)).collect();

        // 2. Перепризначаємо індекси в граничних ребрах і фронті,
        //    відкидаємо ребра, що стали виродженими (a == b).
        let old_bdry_len = self.bdry.len();
        self.bdry = self
            .bdry
            .iter()
            .map(|&(a, b)| (rep[a], rep[b]))
            .filter(|&(a, b)| a != b)
            .collect();
        let removed = old_bdry_len - self.bdry.len();

        self.front = self
            .front
            .iter()
            .map(|&(a, b)| (rep[a], rep[b]))
            .filter(|&(a, b)| a != b)
            .collect();

        // 3. Трикутники: перепризначаємо вузли, видаляємо вироджені,
        //    оновлюємо індекси сусідів у adj.
        let mut tri_map: Vec<Option<usize>> = vec![None; self.tris.len()];
        let mut new_tris = Vec::with_capacity(self.tris.len());
        let mut new_adj = Vec::with_capacity(self.adj.len());
        for (t, &(a, b, c)) in self.tris.iter().enumerate() {
            let (a, b, c) = (rep[a], rep[b], rep[c]);
            if a == b || b == c || a == c {
                continue;
            }
            tri_map[t] = Some(new_tris.len());
            new_tris.push((a, b, c));
            new_adj.push(self.adj[t]);
        }
        for nb in new_adj.iter_mut() {
            for slot in nb.iter_mut() {
                *slot = slot.and_then(|k| tri_map[k]);
            }
        }
        self.tris = new_tris;
        self.adj = new_adj;

        // 4. Видаляємо невикористані вузли та ущільнюємо індекси.
        let mut used = vec![false; n];
        for &(a, b) in self.bdry.iter().chain(self.front.iter()) {
            used[a] = true;
            used[b] = true;
        }
        for &(a, b, c) in &self.tris {
            used[a] = true;
            used[b] = true;
            used[c] = true;
        }

        let mut new_index = vec![usize::MAX; n];
        let mut new_pts = Vec::with_capacity(n);
        for i in 0..n {
            if used[i] {
                new_index[i] = new_pts.len();
                new_pts.push(self.pts[i]);
            }
        }
        self.pts = new_pts;

        for e in self.bdry.iter_mut().chain(self.front.iter_mut()) {
            *e = (new_index[e.0], new_index[e.1]);
        }
        for t in self.tris.iter_mut() {
            *t = (new_index[t.0], new_index[t.1], new_index[t.2]);
        }

        removed
    }
    fn split(&mut self, index: usize, factor: f64) -> usize {
        let segment = (self.pts[self.bdry[index].0], self.pts[self.bdry[index].1]);
        let p = util::orthogonal(&segment, 2.0);
        let mid = match util::bisection(self.f, &p, 50, TOLERANCE) {
            Ok(m) => m,
            Err(_) => util::center(&segment),
        };
        if util::distance(&segment, &mid) >= factor * util::length(&segment) {
            self.pts.push(mid);
            let old = self.bdry[index].1;
            self.bdry[index].1 = self.pts.len() - 1;
            self.bdry.push((self.pts.len() - 1, old));
            return 1;
        }
        0
    }

    fn edge_coord(&self, edge_begin: usize, edge_end: usize) -> (Point, Point) {
        (self.pts[edge_begin], self.pts[edge_end])
    }

    // Найкоротше ребро фронту
    fn get_min_edge(&self, edges: &Vec<Edge>) -> (Edge, usize) {
        let mut edge_index = 0;
        let mut edge_len = f64::MAX;
        for i in 0..edges.len() {
            let len = util::length(&self.edge_coord(edges[i].0, edges[i].1));
            if len < edge_len {
                edge_len = len;
                edge_index = i;
            }
        }
        (edges[edge_index], edge_index)
    }
    #[allow(dead_code)]
    fn get_max_edge(&self, edges: &Vec<Edge>) -> (Edge, usize) {
        let mut edge_index = 0;
        let mut edge_len = 0.0;
        for i in 0..edges.len() {
            let len = util::length(&self.edge_coord(edges[i].0, edges[i].1));
            if len > edge_len {
                edge_len = len;
                edge_index = i;
            }
        }
        (edges[edge_index], edge_index)
    }


    // 'Ідеальна' точка для ребра
    fn get_ideal_point(&self, edge: &Edge) -> (Point, Point, Point) {
        let (a, b) = (self.pts[edge.0], self.pts[edge.1]);
        let len = util::length(&(a, b));
        let mid = Point::new((a.x + b.x) / 2.0, (a.y + b.y) / 2.0);
        let n = Point::new(-(b.y - a.y) / len, (b.x - a.x) / len);  // ліва нормаль
        let hgt = 3.0_f64.sqrt() / 2.0 * self.h;
        //let hgt = 3.0_f64.sqrt() / 2.0 * len;
        (Point::new(mid.x + n.x * hgt, mid.y + n.y * hgt), mid, n)
    }

    // Перевірка допустимості трикутника (a, b, c) відносно поточного фронту
    fn valid(&self, edge: &Edge, c: &Point, i: Option<usize>) -> bool {
        let(a, b)  = (self.pts[edge.0], self.pts[edge.1]);
        if util::cross(&a, &b, &c) < TOLERANCE {
            return false;  // C має бути зліва від ab
        }
        // 1) жодна інша вершина фронту не лежить усередині/на сторонах
        for e in &self.front {
            for v in [e.0, e.1] {
                if v == edge.0 || v == edge.1 || Some(v) == i {
                    continue;
                }
                if util::in_closed_triangle(&self.pts[v], &a, &b, &c) {
                    return false;
                }
            }
        }
        // 2) нові ребра (a, c), (c, b) не перетинають фронт, дублікатів немає
        for e in &self.front {
            let p = self.pts[e.0];
            let q = self.pts[e.1];
            if e.0 != edge.0 && e.1 != edge.0 && Some(e.0) != i && Some(e.1) != i {
                if util::proper_cross(&a, &c, &p, &q) {
                    return false;
                }
            }
            if e.0 != edge.1 && e.1 != edge.1 && Some(e.0) != i && Some(e.1) != i {
                if util::proper_cross(&c, &b, &p, &q) {
                    return false;
                }
            }
            if i != None && ((e.0 == edge.0 && Some(e.1) == i) || (Some(e.0) == i && e.1 == edge.1)) {
                return false; // таке ж ребро з тим самим напрямом вже є
            }
        }
        // 3) для нової точки — не надто близько до фронту
        if i == None {
            for e in &self.front {
                if util::distance(&(self.pts[e.0], self.pts[e.1]), c) < 0.3 * self.h {
                    return false;
                }
            }
        }
        true
    }

    // Якщо протилежне ребро є у фронті — видаляємо його, інакше додаємо
    fn toggle(&mut self, a: usize, b: usize) {
        for i in 0..self.front.len() {
            if self.front[i].0 == b && self.front[i].1 == a {
                self.front.remove(i);
                return;
            }
        }
        self.front.push((a, b));
    }

    fn step(&mut self) -> Result<(), String> {
        let hgt = 3.0_f64.sqrt() / 2.0 * self.h;
        // Найкоротше ребро фронту
        let (edge, edge_idx) = self.get_min_edge(&self.front);
//        let (edge, edge_idx) = self.get_max_edge(&self.front);
        let (ideal, mid, n) = self.get_ideal_point(&edge);
        //let len = util::length(&self.edge_coord(self.front[edge_idx].0, self.front[edge_idx].1));
        // let hgt = 3.0_f64.sqrt() / 2.0 * len;

        // Унікальні вершини фронту
        let mut fv = HashSet::<usize>::new();
        for e in &self.front {
            fv.insert(e.0);
            fv.insert(e.1);
        }
        let mut best_idx: Option<usize> = None;
        let mut best_pt = Point::new(0.0, 0.0);
        let mut best_score = -1.0;
        // Кандидати: наявні вершини фронту поблизу ідеальної точки
        for v in &fv {
            if *v == edge.0 || *v == edge.1 {
                continue;
            }
            if util::length(&(self.pts[*v], ideal)) > 1.5 * self.h {
                continue;
            }
            if !self.valid(&edge, &self.pts[*v], Some(*v)) {
                continue;
            }
            let s = util::quality(&self.pts[edge.0], &self.pts[edge.1], &self.pts[*v]) + 0.15;  // невеликий бонус наявним вузлам
            if s > best_score {
                best_score = s;
                best_idx = Some(*v);
                best_pt = self.pts[*v];
            }
        }
        // Кандидат: нова точка
        for k in [1.0, 0.8, 0.6] {
            let p = Point::new(mid.x + n.x * hgt * k, mid.y + n.y * hgt * k);
            if !self.valid(&edge, &p, None) {
                continue;
            }
            let s = util::quality(&self.pts[edge.0], &self.pts[edge.1], &p);
            if s > best_score {
                best_score = s;
                best_idx = None;
                best_pt = p;
            }
            break;
        }
        // Запасний варіант: будь-яка вершина фронту
        if best_score < 0.0 {
            for v in fv {
                if v == edge.0 || v == edge.1 {
                    continue;
                }
                if !self.valid(&edge, &self.pts[v], Some(v)) {
                    continue;
                }
                let s = util::quality(&self.pts[edge.0], &self.pts[edge.1], &self.pts[v]);
                if s > best_score {
                    best_score = s;
                    best_idx = Some(v);
                    best_pt = self.pts[v];
                }
            }
        }
        if best_score < 0.0 {
            return Err("Failed to close the front edge".to_string());
        }

        let c = match best_idx {
            Some(val) => val,
            None => {
                self.pts.push(best_pt);
                self.pts.len() - 1
            },
        };
        self.tris.push((edge.0, edge.1, c));
        self.front.remove(edge_idx);
        self.toggle(edge.0, c);
        self.toggle(c, edge.1);

        Ok(())
    }
    pub fn create_mesh(&mut self) -> Result<(), String> {
        let mut iteration = 0;
        let pb = ProgressBar::new_spinner();
        pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.cyan} [{elapsed_precise}] Triangulation - iter {pos} | {msg}",
            )
                .unwrap()
                .tick_strings(&["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"]),
        );
        pb.enable_steady_tick(Duration::from_millis(80));
        self.front = self.bdry.clone();


        //-------------
        // let mut gif = GifRecorder::new("front.gif",800,800,20);
        // gif.add_frame(self, false, false, false, true);
        //-------------


        while !self.front.is_empty() {
            if iteration >= MAX_ITER {
                pb.abandon_with_message(format!(
                    "Stopped: iteration limit exceeded ({MAX_ITER}), the rest of the front: {}",
                    self.front.len()
                ));
                return Err("Too many iterations".to_string());
            }

            if let Err(err) = self.step() {
                pb.abandon_with_message(format!("Error at iteration {iteration}: {err}"));
                return Err(err);
            }

            iteration += 1;
            pb.inc(1);

            if iteration % 50 == 0 || self.front.is_empty() {
                pb.set_message(format!(
                    "front: {}, triangles: {}",
                    self.front.len(),
                    self.tris.len()
                ));
            }
            //---------------------------
            //gif.add_frame(self, false, false, false, true);
            //---------------------------
        }
        pb.finish_with_message(format!("Done: triangles - {}", self.tris.len()));
        Ok(())
    }
    // Ідея: кожне ребро кожного трикутника записується як (min, max, трикутник, номер ребра).
    // Після сортування однакові ребра стоять поруч: група з 1 елемента — гранична ребро,
    // з 2 — спільне ребро двох сусідів, з 3 і більше — некоректна сітка.

    pub fn create_neighbours(&mut self) -> Result<(), String> {
        let n = self.tris.len();

        let mut edges: Vec<(usize, usize, usize, usize)> = Vec::with_capacity(3 * n);
        for (t, tri) in self.tris.iter().enumerate() {
            let (p, q) = (tri.0, tri.1);
            edges.push((p.min(q), p.max(q), t, 0));
            let (p, q) = (tri.1, tri.2);
            edges.push((p.min(q), p.max(q), t, 1));
            let (p, q) = (tri.2, tri.0);
            edges.push((p.min(q), p.max(q), t, 2));
        }
        edges.sort_unstable();

        let pb = ProgressBar::new_spinner();
        pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.cyan} [{elapsed_precise}] Find neighbours - iter {pos} | {msg}",
            )
                .unwrap()
                .tick_strings(&["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"]),
        );
        self.adj = vec![[None; 3]; n];
        let mut i = 0;
        while i < edges.len() {
            let mut j = i + 1;
            while j < edges.len() && edges[j].0 == edges[i].0 && edges[j].1 == edges[i].1 {
                j += 1;
            }
            match j - i {
                1 => {} // граничне ребро: сусіда немає
                2 => {
                    let (_, _, t1, k1) = edges[i];
                    let (_, _, t2, k2) = edges[i + 1];
                    self.adj[t1][k1] = Some(t2);
                    self.adj[t2][k2] = Some(t1);
                }
                m => {
                    return Err(format!("edge ({}, {}) belongs {} triangles", edges[i].0, edges[i].1, m));
                }
            }
            i = j;
            pb.inc(1);

            if i % 50 == 0 {
                pb.set_message(format!("edges: {}", i));
            }
        }
        pb.finish_with_message(format!("Done: neighbours - {}", self.adj.len()));

        // println!("{:?}", self.tris);
        // println!();
        // println!("{:?}", self.adj);
        Ok(())
    }
}



// https://x.com/cassandras95
// https://x.com/misaauroraa
// https://x.com/NextdoorJoanna
// https://x.com/LaraSarda85
// https://x.com/LunaBloomArt