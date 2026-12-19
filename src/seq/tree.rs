//! Phylogenetic trees: reading Newick and NEXUS trees, rooting, ordering and layout.

use std::collections::HashMap;

use super::formats::nexus_name;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Node {
    /// A tip's name, or an internal node's label (often its support).
    pub name: String,
    /// Length of the branch to the parent.
    pub length: Option<f64>,
    pub parent: Option<usize>,
    pub children: Vec<usize>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Tree {
    pub nodes: Vec<Node>,
    pub root: usize,
}

/// The trees of a file. Each is parsed when it is asked for.
#[derive(Clone, Debug, Default)]
pub struct TreeFile {
    /// Name and Newick text.
    pub trees: Vec<(String, String)>,
    translate: HashMap<String, String>,
}

/// Splits at ';' outside quotes and comments.
fn statements(text: &str) -> Vec<&str> {
    let (mut out, mut start, mut depth, mut quoted) = (Vec::new(), 0, 0, false);
    for (i, c) in text.bytes().enumerate() {
        match c {
            b'\'' if depth == 0 => quoted = !quoted,
            _ if quoted => {}
            b'[' => depth += 1,
            b']' => depth = (depth - 1).max(0),
            b';' if depth == 0 => {
                out.push(&text[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&text[start..]);
    out
}

/// Skips spaces and comments at the start.
fn skip(mut s: &str) -> &str {
    loop {
        s = s.trim_start();
        match s.strip_prefix('[').and_then(|r| r.split_once(']')) {
            Some((_, r)) => s = r,
            None => return s,
        }
    }
}

/// Takes one word (quoted or not) from the start.
fn word(s: &str) -> (String, &str) {
    let s = skip(s);
    if let Some(r) = s.strip_prefix('\'') {
        let mut out = String::new();
        let mut it = r.char_indices().peekable();
        while let Some((i, c)) = it.next() {
            if c == '\'' {
                if it.peek().map(|x| x.1) != Some('\'') {
                    return (out, &r[i + 1..]);
                }
                it.next();
            }
            out.push(c);
        }
        return (out, "");
    }
    let end = s.find(|c: char| c.is_whitespace() || "=,[".contains(c)).unwrap_or(s.len());
    (s[..end].replace('_', " "), &s[end..])
}

impl TreeFile {
    /// Finds the trees in a Newick file or in the TREES blocks of a NEXUS file.
    pub fn read(text: &str) -> Result<TreeFile, String> {
        let mut f = TreeFile::default();
        let nexus = text.trim_start().get(..6).map_or(false, |h| h.eq_ignore_ascii_case("#NEXUS"));
        if !nexus {
            for s in statements(text) {
                if s.contains('(') {
                    f.trees.push((format!("Tree {}", f.trees.len() + 1), s.trim().to_string()));
                }
            }
        } else {
            let mut inside = false;
            let body = text.trim_start().get(6..).unwrap_or("");
            for s in statements(body) {
                let (w, rest) = word(s);
                match w.to_ascii_uppercase().as_str() {
                    "BEGIN" => inside = word(rest).0.eq_ignore_ascii_case("trees"),
                    "END" | "ENDBLOCK" => inside = false,
                    "TRANSLATE" if inside => {
                        let mut rest = rest;
                        loop {
                            let (k, r) = word(rest);
                            let (v, r) = word(r);
                            if k.is_empty() || v.is_empty() {
                                break;
                            }
                            f.translate.insert(k, v);
                            rest = skip(r).strip_prefix(',').unwrap_or("");
                        }
                    }
                    "TREE" | "UTREE" if inside => {
                        let rest = skip(rest);
                        let (name, r) = word(rest.strip_prefix('*').unwrap_or(rest));
                        if let Some(t) = skip(r).strip_prefix('=') {
                            f.trees.push((name, t.trim().to_string()));
                        }
                    }
                    _ => {}
                }
            }
        }
        if f.trees.is_empty() {
            return Err("This file has no trees".into());
        }
        Ok(f)
    }

    pub fn get(&self, i: usize) -> Result<Tree, String> {
        let (_, text) = self.trees.get(i).ok_or("No such tree")?;
        let mut t = Tree::parse(text)?;
        for n in t.nodes.iter_mut().filter(|n| n.children.is_empty()) {
            if let Some(x) = self.translate.get(&n.name) {
                n.name = x.clone();
            }
        }
        Ok(t)
    }
}

/// The support in a comment such as `[&prob=1.00,prob(percent)="100"]`.
fn support(comment: &str) -> Option<String> {
    for field in comment.strip_prefix('&')?.split(',') {
        if let Some((k, v)) = field.split_once('=') {
            if matches!(k.trim_start_matches('&'), "posterior" | "prob" | "bootstrap" | "support") {
                let x: f64 = v.trim_matches('"').parse().ok()?;
                let s = format!("{:.3}", x);
                return Some(s.trim_end_matches('0').trim_end_matches('.').to_string());
            }
        }
    }
    None
}

impl Tree {
    fn add(&mut self, parent: Option<usize>) -> usize {
        let i = self.nodes.len();
        self.nodes.push(Node { parent, ..Default::default() });
        if let Some(p) = parent {
            self.nodes[p].children.push(i);
        }
        i
    }

    /// Reads one Newick tree.
    pub fn parse(text: &str) -> Result<Tree, String> {
        let mut t = Tree::default();
        let mut at = t.add(None);
        let mut s = text;
        let mut closed = false; // the current node's children are complete
        while let Some(c) = s.chars().next() {
            let rest = &s[c.len_utf8()..];
            match c {
                ';' => break,
                c if c.is_whitespace() => s = rest,
                '[' => {
                    let (body, r) = rest.split_once(']').ok_or("The tree has a comment that does not end")?;
                    if let (true, Some(x)) = (closed && t.nodes[at].name.is_empty(), support(body)) {
                        t.nodes[at].name = x;
                    }
                    s = r;
                }
                '(' => {
                    if closed || !t.nodes[at].name.is_empty() {
                        return Err("The tree has a '(' where a comma is expected".into());
                    }
                    at = t.add(Some(at));
                    s = rest;
                }
                ',' => {
                    let p = t.nodes[at].parent.ok_or("The tree has a ',' outside the parentheses")?;
                    at = t.add(Some(p));
                    closed = false;
                    s = rest;
                }
                ')' => {
                    at = t.nodes[at].parent.ok_or("The tree has an unmatched ')'")?;
                    closed = true;
                    s = rest;
                }
                ':' => {
                    let r = skip(rest);
                    let end = r.find(|c: char| !(c.is_ascii_alphanumeric() || "+-.".contains(c))).unwrap_or(r.len());
                    let x: f64 = r[..end].parse().map_err(|_| format!("'{}' is not a branch length", r.chars().take(12).collect::<String>()))?;
                    if !x.is_finite() {
                        return Err(format!("'{}' is not a branch length", &r[..end]));
                    }
                    t.nodes[at].length = Some(x);
                    s = &r[end..];
                }
                '\'' => {
                    let (w, r) = word(s);
                    t.nodes[at].name = w;
                    s = r;
                }
                _ => {
                    let end = s.find(|c: char| "(),:;[".contains(c) || c.is_whitespace()).unwrap_or(s.len());
                    let n = &mut t.nodes[at].name;
                    // A name with spaces is not valid, but easy to understand.
                    if !n.is_empty() {
                        n.push(' ');
                    }
                    n.push_str(&s[..end].replace('_', " "));
                    s = &s[end..];
                }
            }
        }
        if at != t.root {
            return Err("The tree has an unmatched '('".into());
        }
        if t.nodes.len() < 3 {
            return Err("The tree has fewer than two tips".into());
        }
        Ok(t)
    }

    /// Builds a tree from clades that fit together: their tips as bits, label and branch
    /// length. `tips` has the names and branch lengths of the tips.
    pub(crate) fn from_clades(mut clades: Vec<(Vec<u64>, String, f64)>, tips: Vec<(String, Option<f64>)>) -> Tree {
        let mut t = Tree::default();
        let root = t.add(None);
        // Large ones first, so that the last one that holds another is its parent.
        clades.sort_by(|a, b| {
            let size = |c: &[u64]| c.iter().map(|w| w.count_ones()).sum::<u32>();
            size(&b.0).cmp(&size(&a.0)).then_with(|| a.0.cmp(&b.0))
        });
        let mut made: Vec<usize> = Vec::new();
        for (i, (set, label, length)) in clades.iter().enumerate() {
            let parent = (0..i).rev().find(|&j| set.iter().zip(&clades[j].0).all(|(a, b)| a & !b == 0)).map_or(root, |j| made[j]);
            let n = t.add(Some(parent));
            (t.nodes[n].name, t.nodes[n].length) = (label.clone(), Some(*length));
            made.push(n);
        }
        for (r, (name, length)) in tips.into_iter().enumerate() {
            let parent = (0..clades.len()).rev().find(|&j| clades[j].0[r / 64] >> (r % 64) & 1 == 1).map_or(root, |j| made[j]);
            let n = t.add(Some(parent));
            (t.nodes[n].name, t.nodes[n].length) = (name, length);
        }
        t
    }

    /// Nodes with every parent before its children.
    pub fn preorder(&self) -> Vec<usize> {
        let mut out = Vec::with_capacity(self.nodes.len());
        let mut stack = vec![self.root];
        while let Some(n) = stack.pop() {
            out.push(n);
            stack.extend(self.nodes[n].children.iter().rev());
        }
        out
    }

    pub fn is_tip(&self, n: usize) -> bool {
        self.nodes[n].children.is_empty()
    }

    /// Tips from top to bottom.
    pub fn tips(&self) -> Vec<usize> {
        self.preorder().into_iter().filter(|&n| self.is_tip(n)).collect()
    }

    pub fn has_lengths(&self) -> bool {
        self.nodes.iter().any(|n| n.length.map_or(false, |x| x > 0.0))
    }

    /// Branch length for drawing and rooting: never negative.
    fn len(&self, n: usize) -> f64 {
        self.nodes[n].length.unwrap_or(0.0).max(0.0)
    }

    pub fn to_newick(&self) -> String {
        enum Step {
            Open(usize),
            Close(usize),
            Comma,
        }
        let mut out = String::new();
        let mut stack = vec![Step::Open(self.root)];
        while let Some(s) = stack.pop() {
            match s {
                Step::Comma => out.push(','),
                Step::Open(n) if !self.is_tip(n) => {
                    out.push('(');
                    stack.push(Step::Close(n));
                    for (i, &c) in self.nodes[n].children.iter().enumerate().rev() {
                        stack.push(Step::Open(c));
                        if i > 0 {
                            stack.push(Step::Comma);
                        }
                    }
                }
                Step::Open(n) | Step::Close(n) => {
                    if matches!(s, Step::Close(_)) {
                        out.push(')');
                    }
                    let node = &self.nodes[n];
                    if !node.name.is_empty() {
                        out.push_str(&nexus_name(&node.name));
                    }
                    if let Some(x) = node.length {
                        out.push_str(&format!(":{}", x));
                    }
                }
            }
        }
        out.push(';');
        out
    }

    /// Puts small clades above large ones.
    pub fn ladderize(&mut self) {
        let mut tips = vec![0usize; self.nodes.len()];
        for n in self.preorder().into_iter().rev() {
            tips[n] = if self.is_tip(n) { 1 } else { self.nodes[n].children.iter().map(|&c| tips[c]).sum() };
            self.nodes[n].children.sort_by_key(|&c| tips[c]);
        }
    }

    /// Reverses the order of a node's children.
    pub fn rotate(&mut self, n: usize) {
        self.nodes[n].children.reverse();
    }

    /// Removes a root with two branches by making one of them its neighbor's root.
    /// Returns `n`, or the other end's node if `n` became the root.
    pub(crate) fn unroot(&mut self, n: usize) -> usize {
        let [a, b] = self.nodes[self.root].children[..] else { return n };
        let (keep, other) = if self.is_tip(a) { (b, a) } else { (a, b) };
        if self.is_tip(keep) {
            return n;
        }
        if self.nodes[a].length.is_some() || self.nodes[b].length.is_some() {
            self.nodes[other].length = Some(self.len(a) + self.len(b));
        }
        if !self.is_tip(other) && self.nodes[other].name.is_empty() {
            self.nodes[other].name = std::mem::take(&mut self.nodes[keep].name);
        }
        self.nodes[keep].name.clear();
        self.nodes[keep].length = None;
        self.nodes[keep].parent = None;
        self.nodes[keep].children.push(other);
        self.nodes[other].parent = Some(keep);
        self.nodes[self.root].children.clear(); // no longer reachable
        self.root = keep;
        if n == keep {
            other
        } else {
            n
        }
    }

    /// Puts the root on the branch above `n`, at `from_n` from `n` (the middle if `None`).
    /// Supports stay with their branches.
    pub fn root_on(&mut self, n: usize, from_n: Option<f64>) {
        if n == self.root {
            return;
        }
        let n = self.unroot(n);
        let Some(first) = self.nodes[n].parent else { return };
        if self.nodes[self.root].children.len() < 3 && first == self.root {
            return; // two tips
        }
        let total = self.nodes[n].length;
        let near = total.map(|_| from_n.unwrap_or(self.len(n) / 2.0).clamp(0.0, self.len(n)));
        let far = near.map(|x| self.len(n) - x);
        let top = self.add(None);
        // Turn every branch between n and the old root around.
        let (mut below, mut at, mut length, mut label) = (n, Some(first), far, String::new());
        let mut above = top;
        while let Some(p) = at {
            let node = &mut self.nodes[p];
            node.children.retain(|&c| c != below);
            at = node.parent.replace(above);
            let old = (node.length.take(), std::mem::take(&mut node.name));
            (node.length, node.name) = (length, label);
            (length, label) = old;
            self.nodes[above].children.push(p);
            (below, above) = (p, p);
        }
        self.nodes[n].parent = Some(top);
        self.nodes[n].length = near;
        self.nodes[top].children.insert(0, n);
        self.root = top;
    }

    /// The tip farthest from `from`, and the node each was reached from.
    fn farthest(&self, from: usize) -> (usize, f64, Vec<usize>) {
        let mut back = vec![usize::MAX; self.nodes.len()];
        let mut best = (from, 0.0);
        let mut stack = vec![(from, from, 0.0)];
        while let Some((n, via, d)) = stack.pop() {
            back[n] = via;
            if d > best.1 && self.is_tip(n) {
                best = (n, d);
            }
            let near = self.nodes[n].parent.map(|p| (p, self.len(n)));
            for (m, l) in near.into_iter().chain(self.nodes[n].children.iter().map(|&c| (c, self.len(c)))) {
                if m != via {
                    stack.push((m, n, d + l));
                }
            }
        }
        (best.0, best.1, back)
    }

    /// Puts the root halfway between the two most distant tips.
    pub fn root_midpoint(&mut self) {
        if !self.has_lengths() {
            return;
        }
        self.unroot(self.root);
        let a = self.farthest(self.tips()[0]).0;
        let (b, d, back) = self.farthest(a);
        let (mut n, mut left) = (b, d / 2.0);
        while n != a {
            let m = back[n];
            let up = self.nodes[n].parent == Some(m);
            let l = if up { self.len(n) } else { self.len(m) };
            if left <= l {
                return if up { self.root_on(n, Some(left)) } else { self.root_on(m, Some(l - left)) };
            }
            left -= l;
            n = m;
        }
    }

    /// Position of every node: x in branch-length units (or steps), y in tip rows.
    /// Without `lengths`, tips line up on the right.
    pub fn rectangular(&self, lengths: bool) -> Vec<(f64, f64)> {
        let mut pos = vec![(0.0, 0.0); self.nodes.len()];
        let order = self.preorder();
        let mut row = 0.0;
        for &n in &order {
            if self.is_tip(n) {
                pos[n].1 = row;
                row += 1.0;
            }
        }
        for &n in order.iter().rev().filter(|&&n| !self.is_tip(n)) {
            let c = &self.nodes[n].children;
            pos[n].1 = (pos[c[0]].1 + pos[c[c.len() - 1]].1) / 2.0;
            pos[n].0 = c.iter().map(|&c| pos[c].0).fold(0.0, f64::max) + 1.0;
        }
        if lengths {
            for &n in &order {
                pos[n].0 = self.nodes[n].parent.map_or(0.0, |p| pos[p].0 + self.len(n));
            }
        } else {
            let h = pos[self.root].0;
            for &n in &order {
                pos[n].0 = h - pos[n].0;
            }
        }
        pos
    }

    /// Positions for an unrooted drawing (equal angles for every tip), and the direction
    /// of the branch to each node.
    pub fn unrooted(&self, lengths: bool) -> (Vec<(f64, f64)>, Vec<f64>) {
        let order = self.preorder();
        let mut tips = vec![0usize; self.nodes.len()];
        for &n in order.iter().rev() {
            tips[n] = self.nodes[n].children.iter().map(|&c| tips[c]).sum::<usize>().max(1);
        }
        let step = std::f64::consts::TAU / tips[self.root] as f64;
        let mut pos = vec![(0.0, 0.0); self.nodes.len()];
        let mut start = vec![0.0; self.nodes.len()];
        let mut dir = vec![0.0; self.nodes.len()];
        for &n in &order {
            let mut a = start[n];
            for &c in &self.nodes[n].children {
                start[c] = a;
                let w = tips[c] as f64 * step;
                dir[c] = a + w / 2.0;
                a += w;
                let l = if lengths { self.len(c) } else { 1.0 };
                pos[c] = (pos[n].0 + l * dir[c].cos(), pos[n].1 + l * dir[c].sin());
            }
        }
        (pos, dir)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Distance between two tips, by name.
    fn dist(t: &Tree, a: &str, b: &str) -> f64 {
        let find = |n: &str| t.tips().into_iter().find(|&i| t.nodes[i].name == n).unwrap();
        let up = |mut n: usize| {
            let mut v = vec![(n, 0.0)];
            while let Some(p) = t.nodes[n].parent {
                v.push((p, v.last().unwrap().1 + t.len(n)));
                n = p;
            }
            v
        };
        let (a, b) = (up(find(a)), up(find(b)));
        a.iter().find_map(|x| b.iter().find(|y| x.0 == y.0).map(|y| x.1 + y.1)).unwrap()
    }

    #[test]
    fn newick_round_trip() {
        for s in ["(A:1,(B:0.5,C:2)95:0.25,D:-0.01);", "((a,b),(c,d));", "('it''s (one)':1,Homo_sapiens:2)root;"] {
            assert_eq!(Tree::parse(s).unwrap().to_newick(), s);
        }
        let t = Tree::parse(" [&R] (A[&rate=2]:1e-2,\n(B,C)[&prob=9.95e-01,prob_stddev=0]:[&x=1]3.0E0)[c] ;").unwrap();
        assert_eq!(t.to_newick(), "(A:0.01,(B,C)0.995:3);");
        for bad in ["((A,B);", "(A,B));", "(A:x,B);", "A;", "", "(A,B)(C,D);", "(A[,B);", "(A:nan,B);"] {
            assert!(Tree::parse(bad).is_err(), "{}", bad);
        }
        // Very deep trees do not overflow the stack.
        let n = 50_000;
        let deep = format!("{}a{};", "(".repeat(n), ",b)".repeat(n));
        let mut t = Tree::parse(&deep).unwrap();
        t.ladderize();
        assert_eq!((t.tips().len(), t.to_newick().len()), (n + 1, deep.len()));
    }

    #[test]
    fn nexus_trees() {
        let s = "#NEXUS\n[begin trees;]\nbegin taxa; tree x = (no,no); end;\nBegin trees; [ID: 1]\n translate\n 1 Homo_sapiens,\n 2 'Pan; (x)',\n 3 Gorilla\n ;\n tree * con_50 [c] = [&U] (1:1,2:2,3:3);\n TREE b=(1,(2,3));\nend;\n";
        let f = TreeFile::read(s).unwrap();
        assert_eq!(f.trees.iter().map(|t| t.0.as_str()).collect::<Vec<_>>(), ["con 50", "b"]);
        assert_eq!(f.get(0).unwrap().to_newick(), "(Homo_sapiens:1,'Pan; (x)':2,Gorilla:3);");
        assert!(TreeFile::read("#NEXUS\nbegin data; end;").is_err());
        assert_eq!(TreeFile::read("(a,b);\n(c,d);\n").unwrap().trees.len(), 2);
    }

    #[test]
    fn rooting_keeps_distances_and_supports() {
        let s = "(A:1,(B:2,(C:3,D:4)90:5)80:6,(E:7,F:20)70:8);";
        let t = Tree::parse(s).unwrap();
        let pairs = [("A", "B"), ("A", "D"), ("C", "D"), ("B", "F"), ("E", "C")];
        let want: Vec<f64> = pairs.iter().map(|p| dist(&t, p.0, p.1)).collect();
        let check = |t: &Tree| {
            assert_eq!(t.tips().len(), 6);
            for (p, w) in pairs.iter().zip(&want) {
                assert!((dist(t, p.0, p.1) - w).abs() < 1e-9, "{:?} {}", p, t.to_newick());
            }
            for n in t.preorder() {
                assert!(t.nodes[n].children.iter().all(|&c| t.nodes[c].parent == Some(n)));
                assert!(t.is_tip(n) || t.nodes[n].children.len() > 1);
            }
        };
        for n in 1..t.nodes.len() {
            let mut r = t.clone();
            r.root_on(n, None);
            check(&r);
            // Once rooted, root somewhere else.
            for m in r.preorder() {
                let mut q = r.clone();
                q.root_on(m, None);
                check(&q);
            }
        }
        let mut r = t.clone();
        let d = t.tips()[3];
        r.root_on(d, None);
        assert_eq!(r.to_newick(), "(D:2,(C:3,(B:2,(A:1,(E:7,F:20)70:8)80:6)90:5):2);");
        // Farthest tips: D and F, 43 apart.
        let mut m = t.clone();
        m.root_midpoint();
        check(&m);
        let x = m.rectangular(true);
        let at = |n: &str| x[m.tips().into_iter().find(|&i| m.nodes[i].name == n).unwrap()].0;
        assert!((at("D") - 21.5).abs() < 1e-9 && (at("F") - 21.5).abs() < 1e-9, "{}", m.to_newick());
        // Two tips, and no lengths.
        let mut two = Tree::parse("(A:1,B:3);").unwrap();
        two.root_on(1, None);
        two.root_midpoint();
        assert_eq!(two.tips().len(), 2);
        let mut none = Tree::parse("(A,(B,C),D);").unwrap();
        none.root_midpoint();
        none.root_on(1, None);
        assert_eq!(none.to_newick(), "(A,((B,C),D));");
    }

    #[test]
    fn layouts() {
        let t = Tree::parse("(A:1,(B:2,C:3):4);").unwrap();
        let p = t.rectangular(true);
        let tips = t.tips();
        assert_eq!(tips.iter().map(|&n| p[n]).collect::<Vec<_>>(), [(1.0, 0.0), (6.0, 1.0), (7.0, 2.0)]);
        let c = t.rectangular(false);
        assert!(tips.iter().all(|&n| c[n].0 == 2.0) && c[t.root] == (0.0, 0.75));
        let (u, _) = t.unrooted(true);
        let a = u[tips[0]];
        assert!((a.0.hypot(a.1) - 1.0).abs() < 1e-9);
    }
}
