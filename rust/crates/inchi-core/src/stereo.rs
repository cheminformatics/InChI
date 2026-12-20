//! Tetrahedral stereo parities from 2D/3D coordinates and wedge bonds.

// ---- port of C's 2D/3D tetrahedral parity validity (ichister.c set_stereo_atom_parity, Get2DTetrahedralAmbiguity,
// ---- triple_prod_and_min_abs_sine2). Only the "is the parity defined" decision is reproduced.
type V3 = [f64; 3];
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        -(a[0] * b[2] - a[2] * b[0]),
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn len3(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn triple(a: V3, b: V3, c: V3) -> (f64, f64) {
    let ab = cross(a, b);
    let d = dot(ab, c);
    let (lc, lab) = (len3(c), len3(ab));
    (
        d,
        if lc > 1e-7 && lab > 1e-7 {
            d / (lc * lab)
        } else {
            0.0
        },
    )
}
fn min_sine3(p: [V3; 3]) -> f64 {
    let s = |a, b, c| triple(a, b, c).1.abs();
    s(p[0], p[1], p[2])
        .min(s(p[1], p[2], p[0]))
        .min(s(p[2], p[0], p[1]))
}
fn in_one_plane3(p: [V3; 3], ms: f64) -> bool {
    min_sine3(p) <= ms
}
fn in_one_plane4(p: [V3; 4], ms: f64) -> bool {
    let mut best = f64::MAX;
    for k in 0..4 {
        let mut c = [[0.0; 3]; 3];
        let mut j = 0;
        for i in 0..4 {
            if i != k {
                c[j] = sub(p[i], p[k]);
                j += 1;
            }
        }
        best = best.min(min_sine3(c));
    }
    best <= ms
}

const T2D_OKAY: i32 = 1;
const T2D_WARN: i32 = 2;
const T2D_UNDF: i32 = 4;

fn tetra_2d_ambiguity(c: &[V3; 4], n: usize, min_angle: f64) -> i32 {
    use std::f64::consts::PI;
    let two_pi = 2.0 * PI;
    let d_pi_max = 2.0 * (1.0f64).atan2(7.0f64.sqrt());
    let mut dir = [0.0f64; 4];
    let mut typ = [0i32; 4];
    let mut order = [0usize; 4];
    let (mut num_up, mut num_dn) = (0, 0);
    for i in 0..n {
        let mut a = c[i][1].atan2(c[i][0]);
        if a < 0.0 {
            a += two_pi;
        }
        dir[i] = a;
        typ[i] = if c[i][2] > 0.0 {
            1
        } else if c[i][2] < 0.0 {
            -1
        } else {
            0
        };
        if typ[i] > 0 {
            num_up += 1
        } else if typ[i] < 0 {
            num_dn += 1
        }
        order[i] = i;
    }
    if num_up < num_dn {
        for i in 0..n {
            typ[i] = -typ[i];
        }
        std::mem::swap(&mut num_up, &mut num_dn);
    }
    if num_up == 0 {
        return T2D_UNDF;
    }
    // insertion sort by direction (stable)
    for i in 1..n {
        let mut j = i;
        while j > 0 && dir[order[j - 1]] > dir[order[j]] {
            order.swap(j - 1, j);
            j -= 1;
        }
    }
    let (mut first_up, mut len_up) = (0usize, 0usize);
    if num_up == n {
        len_up = n;
    } else {
        let (mut cur_len, mut prev_up, mut cur_first) = (0usize, false, 0usize);
        let mut i = 0;
        while i < n || prev_up {
            if typ[order[i % n]] > 0 {
                if prev_up {
                    cur_len += 1;
                } else {
                    prev_up = true;
                    cur_len = 1;
                    cur_first = i % n;
                }
            } else if prev_up {
                if cur_len > len_up {
                    first_up = cur_first;
                    len_up = cur_len;
                }
                prev_up = false;
            }
            i += 1;
        }
    }
    // FIX_2D_STEREO_BORDER_CASE == 0, bFix2DstereoBorderCase (PES_BIT_FIX_SP3_BUG) assumed set
    const ZERO_ANGLE: f64 = 0.000001;
    if n - len_up >= 2 {
        for i in 1..(n - len_up) {
            let next2 = (first_up + len_up + i) % n;
            if typ[order[next2]] > 0 {
                let next1 = (first_up + len_up) % n;
                if (dir[order[next1]] - dir[order[next2]]).abs() < ZERO_ANGLE {
                    order.swap(next1, next2);
                    len_up += 1;
                    break;
                }
            }
        }
    }
    if n - len_up >= 2 {
        for i in 1..(n - len_up) {
            let next2 = (first_up + n - i - 1) % n;
            if typ[order[next2]] > 0 {
                let next1 = (first_up + n - 1) % n;
                if (dir[order[next1]] - dir[order[next2]]).abs() < ZERO_ANGLE {
                    order.swap(next1, next2);
                    first_up = next1;
                    len_up += 1;
                    break;
                }
            }
        }
    }
    let alpha0 = dir[order[first_up]];
    let fu = order[first_up];
    for i in 0..n {
        if i == fu {
            dir[i] = 0.0;
        } else {
            let mut a = dir[i] - alpha0;
            if a < 0.0 {
                a += two_pi;
            }
            dir[i] = a;
        }
    }
    let d = |k: usize| dir[order[k % n]];
    let ty = |k: usize| typ[order[k % n]];
    let mut ret;
    if n == 3 {
        match num_up {
            0 => return T2D_UNDF,
            1 => {
                if num_dn > 0 {
                    ret = T2D_UNDF | T2D_WARN;
                } else {
                    let mut a = d(first_up + 2) - d(first_up + 1);
                    if a < 0.0 {
                        a += two_pi;
                    }
                    ret = if a - PI < -min_angle || a - PI > min_angle {
                        T2D_OKAY
                    } else {
                        T2D_UNDF | T2D_WARN
                    };
                }
            }
            2 => {
                if num_dn > 0 {
                    let mut alpha = d(first_up + 1) - d(first_up);
                    if alpha < 0.0 {
                        alpha += two_pi;
                    }
                    if alpha > PI - min_angle {
                        ret = T2D_OKAY;
                    } else if alpha < two_pi / 3.0 - min_angle {
                        ret = T2D_UNDF | T2D_WARN;
                    } else {
                        let mut bis = (d(first_up) + d(first_up + 1)) / 2.0 - PI;
                        if bis < 0.0 {
                            bis += two_pi;
                        }
                        let limit = if alpha < two_pi / 3.0 + min_angle {
                            min_angle * 1.5
                        } else {
                            alpha * 1.5 - PI
                        };
                        let ang = d(first_up + 2);
                        ret = if bis - ang < -limit || bis - ang > limit {
                            T2D_UNDF | T2D_WARN
                        } else {
                            T2D_OKAY
                        };
                    }
                } else {
                    ret = T2D_OKAY;
                }
            }
            3 => ret = T2D_OKAY,
            _ => return -1,
        }
    } else if n == 4 {
        match num_up {
            0 => return T2D_UNDF,
            1 => {
                if num_dn > 0 {
                    if ty(first_up + 2) < 0 {
                        let mut a = d(first_up + 3) - d(first_up + 1);
                        if a < 0.0 {
                            a += two_pi;
                        }
                        ret = if (a - PI).abs() < d_pi_max + min_angle {
                            T2D_UNDF | T2D_WARN
                        } else {
                            T2D_OKAY
                        };
                    } else {
                        ret = T2D_OKAY;
                    }
                } else {
                    ret = T2D_OKAY;
                    let mut a = d(first_up + 3) - d(first_up + 1);
                    if a < 0.0 {
                        a += two_pi;
                    }
                    if a < PI - min_angle {
                        ret |= T2D_WARN;
                    }
                }
            }
            2 => {
                if len_up == 1 {
                    ret = T2D_OKAY;
                } else {
                    let a = (two_pi - (d(first_up + 3) - d(first_up))).abs();
                    let al = (d(first_up + 2) - d(first_up + 1)).abs();
                    ret = if (a < 2.0 * ZERO_ANGLE && al > min_angle)
                        || (al < 2.0 * ZERO_ANGLE && a > min_angle)
                    {
                        T2D_OKAY | T2D_WARN
                    } else {
                        T2D_UNDF | T2D_WARN
                    };
                }
            }
            3 => {
                ret = T2D_OKAY;
                let mut a = d(first_up + 2) - d(first_up);
                if a < 0.0 {
                    a += two_pi;
                }
                if a < PI - min_angle {
                    ret |= T2D_WARN;
                }
            }
            4 => ret = T2D_UNDF | T2D_WARN,
            _ => return -1,
        }
        if ret == T2D_OKAY {
            for i in 0..n {
                let mut a = d(i + n - 1) - d(i);
                if a < 0.0 {
                    a += two_pi;
                }
                if a < PI - min_angle {
                    ret |= T2D_WARN;
                    break;
                }
            }
        }
    } else {
        return -1;
    }
    ret
}

/// The parity of a tetrahedral centre with four neighbours, or three with the fourth (`add`: an implicit H or a
/// lone pair) appended: `Some(1)` odd, `Some(2)` even, `None` undefined. `num_z`: neighbours out of the plane
/// (wedges, or any neighbour of a 3D centre); `b2d`: all of those are wedges.
pub fn c_parity(nb: &[[f64; 3]], add: bool, num_z: usize, b2d: bool) -> Option<u8> {
    const MIN_SINE: f64 = 0.03;
    const MIN_ANGLE: f64 = 0.10;
    const MIN_BOND_LEN: f64 = 0.000001;
    let j1 = nb.len();
    let has_h = add;
    if j1 != 3 + usize::from(!add) {
        return None;
    }
    let mut c = [[0.0f64; 3]; 4];
    let (mut rmax, mut rmin) = (0.0f64, 0.0f64);
    for j in 0..j1 {
        let z = len3(nb[j]);
        if z < MIN_BOND_LEN {
            return None;
        }
        c[j] = [nb[j][0] / z, nb[j][1] / z, nb[j][2] / z];
        rmax = if j > 0 { rmax.max(z) } else { z };
        rmin = if j > 0 { rmin.min(z) } else { z };
    }
    if rmin / rmax < MIN_SINE {
        return None;
    }
    if j1 == 3 {
        if num_z == 0 || in_one_plane3([c[0], c[1], c[2]], MIN_SINE) {
            return None;
        }
        let s = [
            c[0][0] + c[1][0] + c[2][0],
            c[0][1] + c[1][1] + c[2][1],
            c[0][2] + c[1][2] + c[2][2],
        ];
        c[3] = [-s[0], -s[1], -s[2]];
        let z = len3(c[3]);
        if z > 1.0 {
            rmax *= z;
        } else {
            rmin *= z;
        }
        if z < MIN_BOND_LEN || rmin / rmax < MIN_SINE {
            return None;
        }
    } else if num_z == 0 || in_one_plane4(c, MIN_SINE) {
        return None;
    }
    let mut n2d = 0;
    if b2d {
        n2d = tetra_2d_ambiguity(&c, if has_h { 3 } else { 4 }, MIN_ANGLE);
        if n2d < 0 {
            return None;
        }
        if n2d & T2D_UNDF != 0 {
            return None;
        }
    }
    let o = c[0];
    let a = sub(c[1], o);
    let b = sub(c[2], o);
    let cc = sub(c[3], o);
    let center = [-o[0], -o[1], -o[2]];
    let _ = center;
    let (ret, mut sine_value) = triple(a, b, cc);
    sine_value = sine_value.abs();
    let e2 = sub(b, a); // e[2]
    let e1 = sub(a, cc); // e[1]
    let e0 = sub(cc, b); // e[0]
    let (e03, e13, e23, e02, e12, e01) = (len3(a), len3(b), len3(cc), len3(e1), len3(e0), len3(e2));
    let mut max_e = e03;
    let mut min_e = e03;
    if min_e > e13 {
        min_e = e13;
    }
    if min_e > e01 {
        min_e = e01;
    }
    let mut min_no = min_e;
    if min_e > e23 {
        min_e = e23;
    }
    if min_e > e02 {
        min_e = e02;
    }
    if min_e > e12 {
        min_e = e12;
    }
    if max_e < e13 {
        max_e = e13;
    }
    if max_e < e01 {
        max_e = e01;
    }
    let mut max_no = max_e;
    if max_e < e23 {
        max_e = e23;
    }
    if max_e < e02 {
        max_e = e02;
    }
    if max_e < e12 {
        max_e = e12;
    }
    if !has_h {
        min_no = min_e;
        max_no = max_e;
    }
    const MAX_EDGE_RATIO: f64 = 2.5;
    let long_edges = if has_h {
        max_no < MAX_EDGE_RATIO * min_no
    } else {
        max_e < MAX_EDGE_RATIO * min_e
    };
    let mut min_sine;
    if sine_value > MIN_SINE {
        let prod = ret.abs();
        let s0 = prod / len3(cross(b, cc));
        let s1 = prod / len3(cross(a, cc));
        let s2 = prod / len3(cross(a, b));
        let s3 = prod / len3(cross(e0, e1));
        let mut m = 9999.0f64;
        for v in [
            s0 / e01,
            s0 / e02,
            s0 / e03,
            s1 / e01,
            s1 / e12,
            s1 / e13,
            s2 / e02,
            s2 / e12,
            s2 / e23,
            s3 / e03,
            s3 / e13,
            s3 / e23,
        ] {
            if v < m {
                m = v;
            }
        }
        min_sine = m;
        sine_value = m;
        const MIN_LEN_STRAIGHT: f64 = 1.9;
        const MIN_SINE_SQUARE: f64 = 0.125;
        const MIN_SINE_EDGE: f64 = 0.167;
        if long_edges && !has_h && max_e >= MIN_LEN_STRAIGHT && sine_value < MIN_SINE_SQUARE {
            min_sine = MIN_SINE / 2.0;
        }
        if long_edges && sine_value < MIN_SINE_SQUARE && sine_value < MIN_SINE_EDGE * min_no {
            min_sine = MIN_SINE / 2.0;
        }
    } else {
        min_sine = sine_value;
    }
    let defined = ret.abs() > 1e-12
        && (min_sine > MIN_SINE || (min_sine.abs() > 1e-12 && (n2d & T2D_OKAY) != 0));
    let parity = if ret > 0.0 { 2 } else { 1 };
    defined.then_some(if j1 == 3 { 3 - parity } else { parity })
}

pub mod calc;
pub mod chain;
pub mod geom;
pub mod known;
pub mod parities;
pub mod symm_paths;
pub mod tie;
pub mod unmark;
