//! Fast 256-bit truth-table arithmetic (`[u64; 4]`, 32-byte aligned for AVX2),
//! epoch-stamped zero-alloc flat hash tables, wire bitsets, and XorShift64* RNG.

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default, Debug)]
#[repr(align(32))]
pub struct Bits256(pub [u64; 4]);

impl Bits256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ALL: Self = Self([u64::MAX, u64::MAX, u64::MAX, u64::MAX]);

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    #[inline(always)]
    pub fn xor(self, rhs: Self) -> Self {
        Self([
            self.0[0] ^ rhs.0[0],
            self.0[1] ^ rhs.0[1],
            self.0[2] ^ rhs.0[2],
            self.0[3] ^ rhs.0[3],
        ])
    }

    #[inline(always)]
    pub fn and(self, rhs: Self) -> Self {
        Self([
            self.0[0] & rhs.0[0],
            self.0[1] & rhs.0[1],
            self.0[2] & rhs.0[2],
            self.0[3] & rhs.0[3],
        ])
    }

    #[inline(always)]
    pub fn or(self, rhs: Self) -> Self {
        Self([
            self.0[0] | rhs.0[0],
            self.0[1] | rhs.0[1],
            self.0[2] | rhs.0[2],
            self.0[3] | rhs.0[3],
        ])
    }

    #[inline(always)]
    pub fn not(self) -> Self {
        Self([!self.0[0], !self.0[1], !self.0[2], !self.0[3]])
    }

    #[inline(always)]
    pub fn xnor(self, rhs: Self) -> Self {
        Self([
            !(self.0[0] ^ rhs.0[0]),
            !(self.0[1] ^ rhs.0[1]),
            !(self.0[2] ^ rhs.0[2]),
            !(self.0[3] ^ rhs.0[3]),
        ])
    }

    #[inline(always)]
    pub fn popcnt(self) -> u32 {
        self.0[0].count_ones()
            + self.0[1].count_ones()
            + self.0[2].count_ones()
            + self.0[3].count_ones()
    }

    #[inline(always)]
    pub fn set_bit(&mut self, idx: usize) {
        self.0[idx >> 6] |= 1u64 << (idx & 63);
    }

    /// 1-cycle canonical representative of `{self, !self}`: bit 0 is always 0.
    /// Returns `(canonical, was_flipped)`.
    #[inline(always)]
    pub fn canon(self) -> (Self, bool) {
        if (self.0[0] & 1) != 0 {
            (self.not(), true)
        } else {
            (self, false)
        }
    }

    /// Fast 64-bit avalanche hash of all 256 bits.
    #[inline(always)]
    pub fn hash64(self) -> u64 {
        let mut h = self.0[0].wrapping_mul(0x9E37_79B9_7F4A_7C15);
        h ^= self.0[1].wrapping_mul(0xBF58_476D_1CE4_E5B9);
        h = h.rotate_left(27) ^ self.0[2].wrapping_mul(0x94D0_49BB_1331_11EB);
        h = h.rotate_left(31) ^ self.0[3].wrapping_mul(0xD6E8_FEB8_6659_FD93);
        h ^= h >> 30;
        h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        h ^ (h >> 27)
    }
}

/// Fixed-capacity stack-friendly wire bitset supporting up to 768 wires (`[u64; 12]`).
pub const MAX_WIRES: usize = 768;
pub const WSET_WORDS: usize = MAX_WIRES / 64;

#[derive(Clone, Copy, PartialEq, Eq, Default, Debug)]
pub struct WireSet {
    pub w: [u64; WSET_WORDS],
}

impl WireSet {
    pub const EMPTY: Self = Self { w: [0; WSET_WORDS] };

    #[inline(always)]
    pub fn set(&mut self, idx: usize) {
        debug_assert!(idx < MAX_WIRES);
        self.w[idx >> 6] |= 1u64 << (idx & 63);
    }

    #[inline(always)]
    pub fn contains(&self, idx: usize) -> bool {
        debug_assert!(idx < MAX_WIRES);
        ((self.w[idx >> 6] >> (idx & 63)) & 1) != 0
    }

    #[inline(always)]
    pub fn union_with(&mut self, other: &Self, n_words: usize) {
        for i in 0..n_words {
            self.w[i] |= other.w[i];
        }
    }

    #[inline(always)]
    pub fn union_of(a: &Self, b: &Self, n_words: usize) -> Self {
        let mut out = Self::EMPTY;
        for i in 0..n_words {
            out.w[i] = a.w[i] | b.w[i];
        }
        out
    }
}

/// Zero-alloc epoch-stamped open-addressed hash map from `Bits256 -> V`.
/// Calling `clear()` increments a single `u32` epoch counter (O(1), ~1 ns)!
pub struct FlatMap256<V: Copy + Default> {
    mask: usize,
    epoch: u32,
    epochs: Vec<u32>,
    keys: Vec<Bits256>,
    vals: Vec<V>,
}

impl<V: Copy + Default> FlatMap256<V> {
    pub fn with_capacity(min_cap: usize) -> Self {
        let cap = (min_cap * 2).next_power_of_two().max(64);
        Self {
            mask: cap - 1,
            epoch: 1,
            epochs: vec![0; cap],
            keys: vec![Bits256::ZERO; cap],
            vals: vec![V::default(); cap],
        }
    }

    #[inline(always)]
    pub fn clear(&mut self) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.epochs.fill(0);
            self.epoch = 1;
        }
    }

    #[inline(always)]
    pub fn ensure_cap(&mut self, needed: usize) {
        let want = (needed * 2).next_power_of_two().max(64);
        if want > self.epochs.len() {
            *self = Self::with_capacity(needed);
        }
    }

    #[inline(always)]
    pub fn get(&self, key: Bits256) -> Option<V> {
        let mut idx = (key.hash64() as usize) & self.mask;
        let ep = self.epoch;
        loop {
            if self.epochs[idx] != ep {
                return None;
            }
            if self.keys[idx] == key {
                return Some(self.vals[idx]);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Insert only if key is not already present. Returns true if inserted.
    #[inline(always)]
    pub fn insert_if_absent(&mut self, key: Bits256, val: V) -> bool {
        let mut idx = (key.hash64() as usize) & self.mask;
        let ep = self.epoch;
        loop {
            if self.epochs[idx] != ep {
                self.epochs[idx] = ep;
                self.keys[idx] = key;
                self.vals[idx] = val;
                return true;
            }
            if self.keys[idx] == key {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    pub fn insert_overwrite(&mut self, key: Bits256, val: V) {
        let mut idx = (key.hash64() as usize) & self.mask;
        let ep = self.epoch;
        loop {
            if self.epochs[idx] != ep || self.keys[idx] == key {
                self.epochs[idx] = ep;
                self.keys[idx] = key;
                self.vals[idx] = val;
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Fast XorShift64* PRNG.
#[derive(Clone, Copy)]
pub struct Rng(pub u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(if seed == 0 { 0x9E37_79B9_7F4A_7C15 } else { seed })
    }

    #[inline(always)]
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    #[inline(always)]
    pub fn usize(&mut self, n: usize) -> usize {
        if n <= 1 {
            0
        } else {
            (self.next_u64() as usize) % n
        }
    }

    #[inline(always)]
    pub fn f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        for i in (1..n).rev() {
            let j = self.usize(i + 1);
            slice.swap(i, j);
        }
    }
}
