use crate::bits::BitVec;
use std::fs;
use std::path::Path;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<BitVec>, // data[r] has bit c set iff M[r][c] == 1
}

impl Matrix {
    pub fn load_nist<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let txt = fs::read_to_string(path.as_ref()).map_err(|e| format!("read err: {}", e))?;
        let lines: Vec<&str> = txt
            .lines()
            .map(|l| l.trim())
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .collect();
        if lines.is_empty() {
            return Err("empty matrix file".into());
        }
        let mut idx = 0;
        if lines[idx] == "1" {
            idx += 1;
        }
        let parts: Vec<&str> = lines[idx].split_whitespace().collect();
        let (rows, cols) = if parts.len() == 2
            && parts.iter().all(|p| p.chars().all(|c| c.is_ascii_digit()))
            && lines[idx].chars().any(|c| c != '0' && c != '1' && c != ' ')
        {
            idx += 1;
            (
                parts[0].parse::<usize>().unwrap(),
                parts[1].parse::<usize>().unwrap(),
            )
        } else {
            let r = lines.len() - idx;
            let c = lines[idx].chars().filter(|&ch| ch == '0' || ch == '1').count();
            (r, c)
        };
        if rows > 128 || cols > 128 {
            return Err(format!("matrix {}x{} exceeds u128 limit", rows, cols));
        }
        let mut data = Vec::with_capacity(rows);
        for r in 0..rows {
            let mut bv = BitVec::ZERO;
            let mut c = 0;
            for ch in lines[idx + r].chars() {
                if ch == '0' || ch == '1' {
                    if ch == '1' {
                        bv.set(c);
                    }
                    c += 1;
                }
            }
            if c != cols {
                return Err(format!("row {} has {} cols, expected {}", r, c, cols));
            }
            data.push(bv);
        }
        Ok(Self { rows, cols, data })
    }

    pub fn identity(n: usize) -> Self {
        let data = (0..n).map(BitVec::unit).collect();
        Self { rows: n, cols: n, data }
    }

    pub fn transpose(&self) -> Self {
        let mut data = vec![BitVec::ZERO; self.cols];
        for r in 0..self.rows {
            let mut m = self.data[r].0;
            while m != 0 {
                let c = m.trailing_zeros() as usize;
                data[c].set(r);
                m &= m - 1;
            }
        }
        Self {
            rows: self.cols,
            cols: self.rows,
            data,
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.cols, other.rows);
        let ot = other.transpose();
        let mut data = vec![BitVec::ZERO; self.rows];
        for r in 0..self.rows {
            let row = self.data[r];
            for c in 0..other.cols {
                if (row.0 & ot.data[c].0).count_ones() & 1 == 1 {
                    data[r].set(c);
                }
            }
        }
        Self {
            rows: self.rows,
            cols: other.cols,
            data,
        }
    }

    pub fn invert(&self) -> Result<Self, String> {
        if self.rows != self.cols {
            return Err("non-square matrix".into());
        }
        let n = self.rows;
        let mut a = self.data.clone();
        let mut inv: Vec<BitVec> = (0..n).map(BitVec::unit).collect();
        for col in 0..n {
            let mut piv = None;
            for r in col..n {
                if a[r].get(col) {
                    piv = Some(r);
                    break;
                }
            }
            let piv = piv.ok_or_else(|| format!("singular at col {}", col))?;
            a.swap(col, piv);
            inv.swap(col, piv);
            let prow = a[col];
            let pinv = inv[col];
            for r in 0..n {
                if r != col && a[r].get(col) {
                    a[r] = a[r].xor(prow);
                    inv[r] = inv[r].xor(pinv);
                }
            }
        }
        Ok(Self {
            rows: n,
            cols: n,
            data: inv,
        })
    }

    pub fn direct_xor(&self) -> usize {
        self.data.iter().map(|r| r.weight().saturating_sub(1) as usize).sum()
    }

    pub fn min_depth(&self) -> usize {
        let max_w = self.data.iter().map(|r| r.weight()).max().unwrap_or(1);
        if max_w <= 1 {
            0
        } else {
            (32 - (max_w - 1).leading_zeros()) as usize
        }
    }
}
