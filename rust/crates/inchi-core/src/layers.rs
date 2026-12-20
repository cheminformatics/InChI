//! String output of the layers: `MakeCtStringNew` (+ `GetDfsOrder4CT`), `MakeHString`, Hill formula.

const MAX_ATOMS_MARK: u32 = 32767; // MAX_ATOMS + 1: "deleted" marker in the DFS neighbour lists

/// Neighbour lists from the linear CT (`CreateNeighListFromLinearCT`): lower neighbours
/// ascending first, then higher neighbours ascending. Vertices are canonical numbers - 1.
fn neigh_from_ct(ct: &[u16], n: usize) -> Vec<Vec<u32>> {
    let mut nl: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut vertex = ct[0] as usize - 1;
    for &t in &ct[1..] {
        let nb = t as usize - 1;
        if nb < vertex {
            nl[vertex].push(nb as u32);
            nl[nb].push(vertex as u32);
        } else {
            vertex = nb;
        }
    }
    nl
}

/// `/c` string for a linear CT (`MakeCtStringNew` with `nNum_H == NULL`, decimal numbers,
/// no predecessors). Empty for a single atom.
pub fn ct_string(ct: &[u16], n: usize) -> String {
    if ct.len() <= 1 {
        return String::new();
    }
    let mut nl = neigh_from_ct(ct, n);
    // start: first vertex of minimal degree
    let mut start = 0;
    for i in 1..n {
        if nl[i].len() < nl[start].len() {
            start = i;
        }
    }
    let mut dfs = vec![0u32; n];
    let mut desc = vec![0u32; n];
    let mut cn = vec![0usize; n];
    let mut stack: Vec<usize> = Vec::new();
    let mut ndfs = 0u32;
    ndfs += 1;
    dfs[start] = ndfs;
    desc[start] = 1;
    stack.push(start);
    loop {
        loop {
            let i = *stack.last().unwrap();
            let j = cn[i] + 1;
            if nl[i].len() < j {
                break;
            }
            cn[i] += 1;
            let u = nl[i][j - 1] as usize;
            if dfs[u] == 0 {
                stack.push(u);
                ndfs += 1;
                dfs[u] = ndfs;
                desc[u] += 1;
            } else if stack.len() > 1 && u != stack[stack.len() - 2] && dfs[u] < dfs[i] {
                desc[i] += 1;
            } else {
                nl[i][j - 1] = MAX_ATOMS_MARK;
            }
        }
        let i = stack.pop().unwrap();
        cn[i] = 0;
        if let Some(&par) = stack.last() {
            desc[par] += desc[i];
        } else {
            break;
        }
    }
    // sort: closures (and anything with a smaller DFS number) first, then by number of descendants, then number
    for i in 0..n {
        let cur = dfs[i];
        let key = |x: u32| -> (u32, u32, u32) {
            if x >= MAX_ATOMS_MARK {
                (1, 0, 0)
            } else {
                let d = if cur > dfs[x as usize] {
                    0
                } else {
                    desc[x as usize]
                };
                (0, d, x)
            }
        };
        nl[i].sort_by_key(|&x| key(x));
        let k = nl[i].iter().take_while(|&&x| x < MAX_ATOMS_MARK).count();
        nl[i].truncate(k);
    }
    let mut out = String::new();
    out.push_str(&(start + 1).to_string());
    let mut cn = vec![0usize; n];
    let mut stack = vec![start];
    loop {
        loop {
            let i = *stack.last().unwrap();
            let j = cn[i] + 1;
            if nl[i].len() < j {
                break;
            }
            cn[i] += 1;
            let u = nl[i][j - 1] as usize;
            let len = nl[i].len();
            let delim = if len > 1 {
                if j == 1 {
                    '('
                } else if j == len {
                    ')'
                } else {
                    ','
                }
            } else {
                '-'
            };
            out.push(delim);
            out.push_str(&(u + 1).to_string());
            if dfs[u] > dfs[i] {
                stack.push(u);
            }
        }
        let i = stack.pop().unwrap();
        cn[i] = 0;
        if stack.is_empty() {
            break;
        }
    }
    out
}

/// `/h` string without tautomeric groups (`MakeHString`, `CT_MODE_EQL_H_TOGETHER`, decimal).
/// `h[k]` = number of H on the atom with canonical number k+1.
pub fn h_string(h: &[i32]) -> String {
    if h.iter().all(|&x| x == 0) {
        return String::new();
    }
    let min = h.iter().copied().min().unwrap().min(-4);
    let max = h.iter().copied().max().unwrap().max(16);
    let mut out = String::new();
    let mut next = false;
    for cur in min..=max {
        if cur == 0 {
            continue;
        }
        let mut num_at = h.iter().filter(|&&x| x == cur).count();
        if num_at == 0 {
            continue;
        }
        let mut j = 0;
        while j < h.len() && num_at > 0 {
            if h[j] == cur {
                j += 1;
                let first = j;
                num_at -= 1;
                while j < h.len() && h[j] == cur && num_at > 0 {
                    num_at -= 1;
                    j += 1;
                }
                let mut s = String::new();
                if next {
                    s.push(',');
                }
                next = true;
                s.push_str(&first.to_string());
                if first < j {
                    s.push('-');
                    s.push_str(&j.to_string());
                }
                if num_at == 0 {
                    s.push(if cur > 0 { 'H' } else { 'h' });
                    if cur.abs() > 1 {
                        s.push_str(&cur.abs().to_string());
                    }
                }
                out.push_str(&s);
            } else {
                j += 1;
            }
        }
    }
    out
}

/// Hill-system formula from `(symbol, count)` pairs (H included as a regular entry).
pub fn hill_formula(counts: &std::collections::BTreeMap<String, u32>) -> String {
    let mut out = String::new();
    let mut push = |sym: &str, c: u32| {
        out.push_str(sym);
        if c > 1 {
            out.push_str(&c.to_string());
        }
    };
    if let Some(&c) = counts.get("C") {
        push("C", c);
        if let Some(&h) = counts.get("H") {
            push("H", h);
        }
        for (s, &c) in counts {
            if s != "C" && s != "H" {
                push(s, c);
            }
        }
    } else {
        for (s, &c) in counts {
            push(s, c);
        }
    }
    out
}
