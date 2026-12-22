//! DNA alignment for a chromatogram pair.
//!
//! Needleman–Wunsch with match = +2, mismatch = −1, gap = −2.
//! Equal scores keep the earlier candidate: diagonal, then up, then left.
//! `overlap_align` uses the same scores and leaves gaps at either end free.

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    pub aligned_a: String,
    pub aligned_b: String,
    pub score: i32,
}

const MATCH: i32 = 2;
const MISMATCH: i32 = -1;
const GAP: i32 = -2;

pub fn global_align(a: &str, b: &str) -> Alignment {
    let a = a.as_bytes();
    let b = b.as_bytes();
    let n = a.len();
    let m = b.len();

    if n == 0 && m == 0 {
        return Alignment {
            aligned_a: String::new(),
            aligned_b: String::new(),
            score: 0,
        };
    }
    if n == 0 {
        return Alignment {
            aligned_a: "-".repeat(m),
            aligned_b: String::from_utf8_lossy(b).into_owned(),
            score: GAP * m as i32,
        };
    }
    if m == 0 {
        return Alignment {
            aligned_a: String::from_utf8_lossy(a).into_owned(),
            aligned_b: "-".repeat(n),
            score: GAP * n as i32,
        };
    }

    let cols = m + 1;
    let mut dp = vec![0i32; (n + 1) * cols];
    let mut trace = vec![0u8; (n + 1) * cols];

    for i in 1..=n {
        dp[i * cols] = i as i32 * GAP;
        trace[i * cols] = 1;
    }
    for j in 1..=m {
        dp[j] = j as i32 * GAP;
        trace[j] = 2;
    }

    for i in 1..=n {
        for j in 1..=m {
            let diag = dp[(i - 1) * cols + (j - 1)]
                + if a[i - 1] == b[j - 1] {
                    MATCH
                } else {
                    MISMATCH
                };
            let up = dp[(i - 1) * cols + j] + GAP;
            let left = dp[i * cols + (j - 1)] + GAP;
            let mut best = diag;
            let mut dir = 0u8;
            if up > best {
                best = up;
                dir = 1;
            }
            if left > best {
                best = left;
                dir = 2;
            }
            dp[i * cols + j] = best;
            trace[i * cols + j] = dir;
        }
    }

    let mut i = n;
    let mut j = m;
    let mut out_a = Vec::with_capacity(n + m);
    let mut out_b = Vec::with_capacity(n + m);
    while i > 0 || j > 0 {
        if i > 0 && j > 0 && trace[i * cols + j] == 0 {
            out_a.push(a[i - 1]);
            out_b.push(b[j - 1]);
            i -= 1;
            j -= 1;
        } else if i > 0 && (j == 0 || trace[i * cols + j] == 1) {
            out_a.push(a[i - 1]);
            out_b.push(b'-');
            i -= 1;
        } else {
            out_a.push(b'-');
            out_b.push(b[j - 1]);
            j -= 1;
        }
    }
    out_a.reverse();
    out_b.reverse();

    Alignment {
        aligned_a: String::from_utf8(out_a).unwrap_or_default(),
        aligned_b: String::from_utf8(out_b).unwrap_or_default(),
        score: dp[n * cols + m],
    }
}

/// Overlap alignment. Terminal gaps cost nothing, so two reads can share only
/// the stretch where they meet.
pub fn overlap_align(a: &str, b: &str) -> Alignment {
    let a = a.as_bytes();
    let b = b.as_bytes();
    let n = a.len();
    let m = b.len();
    if n == 0 || m == 0 {
        return Alignment {
            aligned_a: String::new(),
            aligned_b: String::new(),
            score: 0,
        };
    }

    let cols = m + 1;
    let mut dp = vec![0i32; (n + 1) * cols];
    let mut trace = vec![0u8; (n + 1) * cols];
    for i in 1..=n {
        for j in 1..=m {
            let diag = dp[(i - 1) * cols + (j - 1)]
                + if a[i - 1] == b[j - 1] {
                    MATCH
                } else {
                    MISMATCH
                };
            let up = dp[(i - 1) * cols + j] + GAP;
            let left = dp[i * cols + (j - 1)] + GAP;
            let mut best = diag;
            let mut dir = 0u8;
            if up > best {
                best = up;
                dir = 1;
            }
            if left > best {
                best = left;
                dir = 2;
            }
            dp[i * cols + j] = best;
            trace[i * cols + j] = dir;
        }
    }

    let mut best_score = i32::MIN;
    let mut end_i = n;
    let mut end_j = m;
    for i in 0..=n {
        let score = dp[i * cols + m];
        if score > best_score {
            best_score = score;
            end_i = i;
            end_j = m;
        }
    }
    for j in 0..=m {
        let score = dp[n * cols + j];
        if score > best_score {
            best_score = score;
            end_i = n;
            end_j = j;
        }
    }

    let mut i = end_i;
    let mut j = end_j;
    let mut out_a = Vec::new();
    let mut out_b = Vec::new();
    while i > 0 && j > 0 {
        if trace[i * cols + j] == 0 {
            out_a.push(a[i - 1]);
            out_b.push(b[j - 1]);
            i -= 1;
            j -= 1;
        } else if trace[i * cols + j] == 1 {
            out_a.push(a[i - 1]);
            out_b.push(b'-');
            i -= 1;
        } else {
            out_a.push(b'-');
            out_b.push(b[j - 1]);
            j -= 1;
        }
    }
    out_a.reverse();
    out_b.reverse();

    // Keep the unaligned ends beside the overlap so base indexes still match
    // the chromatogram, including the quality values used for the consensus.
    let mut aligned_a = Vec::with_capacity(n + m);
    let mut aligned_b = Vec::with_capacity(n + m);
    aligned_a.extend_from_slice(&a[..i]);
    aligned_b.extend(std::iter::repeat_n(b'-', i));
    aligned_a.extend(std::iter::repeat_n(b'-', j));
    aligned_b.extend_from_slice(&b[..j]);
    aligned_a.extend_from_slice(&out_a);
    aligned_b.extend_from_slice(&out_b);
    aligned_a.extend_from_slice(&a[end_i..]);
    aligned_b.extend(std::iter::repeat_n(b'-', n - end_i));
    aligned_a.extend(std::iter::repeat_n(b'-', m - end_j));
    aligned_b.extend_from_slice(&b[end_j..]);

    Alignment {
        aligned_a: String::from_utf8(aligned_a).unwrap_or_default(),
        aligned_b: String::from_utf8(aligned_b).unwrap_or_default(),
        score: best_score,
    }
}

#[cfg(test)]
mod tests {
    use super::{global_align, overlap_align};

    #[test]
    fn identical_strings_score_two_per_base() {
        let aligned = global_align("ACGT", "ACGT");
        assert_eq!(aligned.score, 8);
        assert_eq!(aligned.aligned_a, "ACGT");
        assert_eq!(aligned.aligned_b, "ACGT");
    }

    #[test]
    fn a_mismatch_scores_minus_one() {
        let aligned = global_align("A", "T");
        assert_eq!(aligned.score, -1);
        assert_eq!(aligned.aligned_a, "A");
        assert_eq!(aligned.aligned_b, "T");
    }

    #[test]
    fn an_end_gap_is_preferred_when_it_ties() {
        let aligned = global_align("AT", "A");
        assert_eq!(aligned.score, 0);
        assert_eq!(aligned.aligned_a, "AT");
        assert_eq!(aligned.aligned_b, "A-");
    }

    #[test]
    fn empty_inputs_are_pure_gaps() {
        assert_eq!(global_align("", "").score, 0);
        let aligned = global_align("AC", "");
        assert_eq!(aligned.aligned_a, "AC");
        assert_eq!(aligned.aligned_b, "--");
        assert_eq!(aligned.score, -4);
    }

    #[test]
    fn overlap_alignment_leaves_the_outer_ends_unaligned() {
        let aligned = overlap_align("GGGGACGT", "ACGTTTTT");
        assert_eq!(aligned.aligned_a, "GGGGACGT----");
        assert_eq!(aligned.aligned_b, "----ACGTTTTT");
        assert_eq!(aligned.score, 8);

        let aligned = overlap_align("ACGTTTTT", "GGGGACGT");
        assert_eq!(aligned.aligned_a, "----ACGTTTTT");
        assert_eq!(aligned.aligned_b, "GGGGACGT----");
        assert_eq!(aligned.score, 8);
    }
}
