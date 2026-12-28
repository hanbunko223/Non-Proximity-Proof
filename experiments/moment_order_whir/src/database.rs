//! Fixed salted Merkle view in original row order. This service only reads the registration.
use super::*;
use std::io::BufWriter;
pub const C: usize = DIM + 1;
pub const MASK: usize = W - N;
const ORIG: &str = if DIM == 960 {
    "cae2270a38a9e5b9deb847fb8dd0f83c4add3dd43947a1a9d45164dc91d11afc"
} else {
    "c05e675d849854591c6d8eafbc77a0a061cf49f708ba8b9d87aa3f459e4a31a6"
};
pub fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{:02x}", x)).collect()
}
pub fn pinned(folder: &Path, name: &str, pin: &str) -> Vec<u8> {
    let b = fs::read(folder.join(name)).unwrap();
    assert_eq!(hex(&Sha256::digest(&b)), pin);
    b
}
pub fn rows(dir: &Path) -> (Vec<u8>, Vec<u8>) {
    (
        pinned(dir, "original.bin", ORIG),
        pinned(
            dir,
            "ordered.bin",
            option_env!("ORDERED_PIN").expect("pin row order"),
        ),
    )
}
pub fn leaf(tag: u8, i: usize, salt: &D, data: &[u8]) -> D {
    hash(tag, &[&(i as u32).to_le_bytes(), salt, data])
}
pub fn save<T: Serialize>(dir: &Path, name: &str, obj: &T) {
    let mut f = BufWriter::new(fs::File::create_new(dir.join(name)).unwrap());
    bincode::serialize_into(&mut f, obj).unwrap();
    f.flush().unwrap();
}
pub fn load<T: serde::de::DeserializeOwned>(dir: &Path, name: &str) -> T {
    bincode::deserialize(&fs::read(dir.join(name)).unwrap()).unwrap()
}
fn id(x: &[u8]) -> usize {
    u32::from_le_bytes(x[..4].try_into().unwrap()) as usize
}
pub struct Statement {
    pub q: Vec<u8>,
    pub t: u64,
    pub h: usize,
}
pub fn distance(x: &[u8], q: &[u8]) -> u64 {
    x.iter()
        .zip(q)
        .map(|(&u, &v)| (u.abs_diff(v) as u64).pow(2))
        .sum()
}
pub struct Reg {
    salts: Vec<D>,
    tree: Vec<D>,
}
#[derive(Clone, Serialize, Deserialize)]
pub struct Answers {
    pub salts: Vec<D>,
    pub paths: Vec<D>,
}
impl Reg {
    pub fn read(path: &Path, root: D) -> Self {
        let mut salts: Vec<D> = load(path, "salt");
        salts.truncate(W);
        salts.shrink_to_fit();
        let tree: Vec<D> = load(path, "answer");
        assert_eq!(tree.len(), 2 * W);
        assert_eq!(tree[1], root);
        Self { salts, tree }
    }
    pub fn answer(&self, raw: &[u8]) -> Answers {
        let mut level: Vec<_> = raw[68 + DIM..]
            .chunks_exact(4 + DIM)
            .map(|x| id(x) + W)
            .collect();
        let salts = level.iter().map(|&i| self.salts[i - W]).collect();
        let mut paths = vec![];
        for _ in 0..20 {
            for &i in &level {
                if level.binary_search(&(i ^ 1)).is_err() {
                    paths.push(self.tree[i ^ 1])
                }
            }
            for i in &mut level {
                *i /= 2
            }
            level.dedup();
        }
        Answers { salts, paths }
    }
}
pub fn validate(raw: &[u8], root: D, answers: &Answers) -> Statement {
    assert_eq!(raw.len(), PUB);
    assert_eq!(raw[..32], root);
    assert_eq!(Some(hex(&raw[32..64]).as_str()), option_env!("ART_PIN"));
    assert_eq!(id(&raw[64 + DIM..]), 100);
    assert_eq!(answers.salts.len(), 100);
    let q: Vec<_> = raw[64..64 + DIM].iter().map(|x| x ^ 128).collect();
    let mut level = vec![];
    assert!(moment::admitted(&q));
    let mut ds = vec![];
    let mut last = None;
    for (row, salt) in raw[68 + DIM..].chunks_exact(4 + DIM).zip(&answers.salts) {
        let i = id(row);
        assert!(i < N && last.is_none_or(|k| i > k));
        last = Some(i);
        level.push((W + i, leaf(20, i, salt, &row[4..])));
        ds.push(distance(
            &row[4..].iter().map(|x| x ^ 128).collect::<Vec<_>>(),
            &q,
        ));
    }
    let mut proofs = answers.paths.iter();
    for _ in 0..20 {
        let mut next = vec![];
        let mut it = level.into_iter().peekable();
        while let Some((i, x)) = it.next() {
            let (l, r) = if i & 1 == 1 {
                (*proofs.next().unwrap(), x)
            } else if it.peek().is_some_and(|z| z.0 == i + 1) {
                (x, it.next().unwrap().1)
            } else {
                (x, *proofs.next().unwrap())
            };
            next.push((i / 2, hash(21, &[&l, &r])));
        }
        level = next;
    }
    assert_eq!(level, vec![(1, root)]);
    assert!(proofs.next().is_none());
    let t = *ds.iter().max().unwrap();
    Statement {
        q,
        t,
        h: ds.iter().filter(|&&v| v < t).count(),
    }
}
pub struct CodeCheck {
    pub ipa: Option<artemis::Weights>,
    pub rhs: E,
}
