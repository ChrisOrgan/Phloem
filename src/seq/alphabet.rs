//! Residue alphabets, IUPAC codes, complements and genetic codes.

/// Complement of one IUPAC nucleotide code, keeping case. Other bytes are unchanged.
pub fn complement_base(b: u8, rna: bool) -> u8 {
    let c = match b.to_ascii_uppercase() {
        b'A' => {
            if rna {
                b'U'
            } else {
                b'T'
            }
        }
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other, // S, W, N, gaps, ?
    };
    if b.is_ascii_lowercase() {
        c.to_ascii_lowercase()
    } else {
        c
    }
}

/// Bit set of the bases (A=1, C=2, G=4, T/U=8) an IUPAC code stands for; 0 if none.
pub fn iupac_bits(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        b'N' | b'?' | b'X' => 15,
        _ => 0,
    }
}

/// IUPAC code for a set of bases.
pub fn iupac_from_bits(bits: u8) -> u8 {
    b"-ACMGRSVTWYHKDBN"[(bits & 15) as usize]
}

/// Regex character class for an IUPAC nucleotide code (for motif search).
pub fn iupac_class(b: u8) -> Option<&'static str> {
    Some(match b.to_ascii_uppercase() {
        b'A' => "[Aa]",
        b'C' => "[Cc]",
        b'G' => "[Gg]",
        b'T' | b'U' => "[TtUu]",
        b'R' => "[AaGgRr]",
        b'Y' => "[CcTtUuYy]",
        b'S' => "[CcGgSs]",
        b'W' => "[AaTtUuWw]",
        b'K' => "[GgTtUuKk]",
        b'M' => "[AaCcMm]",
        b'B' => "[CcGgTtUuBb]",
        b'D' => "[AaGgTtUuDd]",
        b'H' => "[AaCcTtUuHh]",
        b'V' => "[AaCcGgVv]",
        b'N' => "[A-Za-z]",
        _ => return None,
    })
}

/// Turns an IUPAC motif into a regex, allowing line breaks between residues when
/// `across_lines` is set. Returns None for characters that are not IUPAC codes.
pub fn iupac_motif_regex(motif: &str, across_lines: bool) -> Option<String> {
    let mut parts = Vec::new();
    for b in motif.trim().bytes() {
        parts.push(iupac_class(b)?.to_string());
    }
    if parts.is_empty() {
        return None;
    }
    Some(parts.join(if across_lines { r"(?:\r?\n)?" } else { "" }))
}

pub fn is_gap(b: u8) -> bool {
    b == b'-' || b == b'.'
}

pub fn is_missing(b: u8) -> bool {
    matches!(b, b'?' | b'N' | b'n' | b'X' | b'x')
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SeqType {
    Dna,
    Rna,
    Protein,
    /// Discrete characters such as morphology, coded as states 0–9 (and letters).
    Standard,
}

impl SeqType {
    pub fn nexus_name(self) -> &'static str {
        match self {
            SeqType::Dna => "DNA",
            SeqType::Rna => "RNA",
            SeqType::Protein => "PROTEIN",
            SeqType::Standard => "STANDARD",
        }
    }

    pub fn is_nucleotide(self) -> bool {
        matches!(self, SeqType::Dna | SeqType::Rna)
    }
}

/// Guesses the residue type from a sample of residues.
pub fn guess_type<'a>(seqs: impl IntoIterator<Item = &'a [u8]>) -> SeqType {
    let (mut nuc, mut other, mut u, mut t, mut states) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut seen = 0usize;
    'outer: for s in seqs {
        for &b in s {
            if b.is_ascii_digit() || b >= 0x80 {
                states += 1; // a discrete state or a polymorphic set
                seen += 1;
                continue;
            }
            if !b.is_ascii_alphabetic() {
                continue;
            }
            match b.to_ascii_uppercase() {
                b'A' | b'C' | b'G' | b'N' => nuc += 1,
                b'T' => {
                    nuc += 1;
                    t += 1
                }
                b'U' => {
                    nuc += 1;
                    u += 1
                }
                _ => other += 1,
            }
            seen += 1;
            if seen >= 100_000 {
                break 'outer;
            }
        }
    }
    if states > nuc + other {
        SeqType::Standard
    } else if nuc + other == 0 || nuc * 10 >= (nuc + other) * 9 {
        if u > t {
            SeqType::Rna
        } else {
            SeqType::Dna
        }
    } else {
        SeqType::Protein
    }
}

/// An NCBI genetic code: amino acids for the 64 codons in TCAG order.
pub struct GeneticCode {
    pub id: u8,
    pub name: &'static str,
    aas: &'static [u8; 64],
}

pub const GENETIC_CODES: &[GeneticCode] = &[
    GeneticCode { id: 1, name: "Standard", aas: b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG" },
    GeneticCode { id: 2, name: "Vertebrate mitochondrial", aas: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG" },
    GeneticCode { id: 3, name: "Yeast mitochondrial", aas: b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG" },
    GeneticCode {
        id: 4,
        name: "Mold, protozoan, coelenterate mito.; Mycoplasma",
        aas: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    },
    GeneticCode { id: 5, name: "Invertebrate mitochondrial", aas: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG" },
    GeneticCode { id: 6, name: "Ciliate, dasycladacean, Hexamita nuclear", aas: b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG" },
    GeneticCode { id: 9, name: "Echinoderm and flatworm mitochondrial", aas: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG" },
    GeneticCode { id: 11, name: "Bacterial, archaeal and plant plastid", aas: b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG" },
];

pub fn genetic_code(id: u8) -> &'static GeneticCode {
    GENETIC_CODES.iter().find(|c| c.id == id).unwrap_or(&GENETIC_CODES[0])
}

fn tcag_index(bit: u8) -> usize {
    match bit {
        8 => 0, // T
        2 => 1, // C
        1 => 2, // A
        _ => 3, // G
    }
}

impl GeneticCode {
    /// Translates one codon. Ambiguous codons give the amino acid when every reading
    /// agrees and `X` otherwise; `---` gives `-`.
    pub fn codon(&self, c: &[u8]) -> u8 {
        if c.iter().all(|&b| is_gap(b)) {
            return b'-';
        }
        let bits = [iupac_bits(c[0]), iupac_bits(c[1]), iupac_bits(c[2])];
        if bits.contains(&0) {
            return b'X';
        }
        let mut aa = 0u8;
        for b1 in [1u8, 2, 4, 8] {
            if bits[0] & b1 == 0 {
                continue;
            }
            for b2 in [1u8, 2, 4, 8] {
                if bits[1] & b2 == 0 {
                    continue;
                }
                for b3 in [1u8, 2, 4, 8] {
                    if bits[2] & b3 == 0 {
                        continue;
                    }
                    let a = self.aas[16 * tcag_index(b1) + 4 * tcag_index(b2) + tcag_index(b3)];
                    if aa == 0 {
                        aa = a;
                    } else if aa != a {
                        return b'X';
                    }
                }
            }
        }
        aa
    }

    /// Translates a nucleotide sequence from `frame` (0, 1 or 2). Whitespace is skipped.
    pub fn translate(&self, seq: &[u8], frame: usize) -> Vec<u8> {
        let clean: Vec<u8> = seq.iter().copied().filter(|b| !b.is_ascii_whitespace()).collect();
        clean.get(frame.min(clean.len())..).unwrap_or(&[]).chunks_exact(3).map(|c| self.codon(c)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complements() {
        let s: Vec<u8> = b"ACGTRYKMBVDHNacgt-".iter().map(|&b| complement_base(b, false)).collect();
        assert_eq!(s, b"TGCAYRMKVBHDNtgca-");
        assert_eq!(complement_base(b'A', true), b'U');
    }

    #[test]
    fn translation() {
        let std = genetic_code(1);
        assert_eq!(std.translate(b"ATGGCCTAA", 0), b"MA*");
        assert_eq!(std.translate(b"xATGGCC", 1), b"MA");
        // Ambiguity: GCN is always Ala; TTR is Leu; TTY Phe; ATH Ile.
        assert_eq!(std.translate(b"GCNTTRTTYATHNNN---", 0), b"ALFIX-");
        // Vertebrate mito: TGA is Trp, AGA is stop.
        assert_eq!(genetic_code(2).translate(b"TGAAGA", 0), b"W*");
    }

    #[test]
    fn types_and_motifs() {
        assert_eq!(guess_type([b"ACGTNNACGT".as_slice()]), SeqType::Dna);
        assert_eq!(guess_type([b"ACGUUACG".as_slice()]), SeqType::Rna);
        assert_eq!(guess_type([b"MKVLAAGIWQ".as_slice()]), SeqType::Protein);
        assert_eq!(guess_type([b"0120?1(01)2-1".as_slice()]), SeqType::Standard);
        let re = regex::Regex::new(&iupac_motif_regex("GAATTC", false).unwrap()).unwrap();
        assert!(re.is_match("ttgaattcaa"));
        let re = regex::Regex::new(&iupac_motif_regex("RGATCY", true).unwrap()).unwrap();
        assert!(re.is_match("AGAT\nCT"));
        assert_eq!(iupac_from_bits(iupac_bits(b'R') | iupac_bits(b'C')), b'V');
    }
}
