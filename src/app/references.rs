//! Help › References: what to cite for the programs that come with Phloem and the methods it uses.

use egui::{Context, RichText};

/// How to cite Phloem itself.
pub const PHLOEM: &str = concat!("Organ C (2026) Phloem (version ", env!("CARGO_PKG_VERSION"), ") [Computer software]. Zenodo.");
/// Leads to the newest version: the DOI of a version is not known until after it is released.
pub const PHLOEM_DOI: &str = "https://doi.org/10.5281/zenodo.25432453";

struct Reference {
    /// What it is cited for.
    used: &'static str,
    text: &'static str,
    link: &'static str,
}

const fn r(used: &'static str, text: &'static str, link: &'static str) -> Reference {
    Reference { used, text, link }
}

const GROUPS: &[(&str, &[Reference])] = &[
    (
        "Programs that come with Phloem",
        &[
            r("Clustal Omega 1.2.4 (alignment)", "Sievers F, Wilm A, Dineen D, et al. (2011) Fast, scalable generation of high-quality protein multiple sequence alignments using Clustal Omega. Molecular Systems Biology 7: 539.", "https://doi.org/10.1038/msb.2011.75"),
            r("PRANK v.140603 (alignment)", "Löytynoja A, Goldman N (2008) Phylogeny-aware gap placement prevents errors in sequence alignment and evolutionary analysis. Science 320: 1632–1635.", "https://doi.org/10.1126/science.1158395"),
            r("MAFFT 6.903 on Windows (PRANK's first alignment, for its guide tree)", "Katoh K, Toh H (2008) Recent developments in the MAFFT multiple sequence alignment program. Briefings in Bioinformatics 9: 286–298.", "https://doi.org/10.1093/bib/bbn013"),
            r("MAFFT 7.526 on Linux and macOS (the same)", "Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30: 772–780.", "https://doi.org/10.1093/molbev/mst010"),
            r("Exonerate (PRANK's alignment anchors)", "Slater GSC, Birney E (2005) Automated generation of heuristics for biological sequence comparison. BMC Bioinformatics 6: 31.", "https://doi.org/10.1186/1471-2105-6-31"),
            r("DecentTree 1.0.0 (trees from distances)", "Wang W, Barbetti J, Wong T, et al. (2023) DecentTree: scalable neighbour-joining for the genomic era. Bioinformatics 39: btad536.", "https://doi.org/10.1093/bioinformatics/btad536"),
        ],
    ),
    (
        "BLAST searches at NCBI",
        &[
            r("BLAST", "Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ (1990) Basic local alignment search tool. Journal of Molecular Biology 215: 403–410.", "https://doi.org/10.1016/S0022-2836(05)80360-2"),
            r("BLAST+, the version NCBI runs", "Camacho C, Coulouris G, Avagyan V, et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10: 421.", "https://doi.org/10.1186/1471-2105-10-421"),
            r("megablast", "Zhang Z, Schwartz S, Wagner L, Miller W (2000) A greedy algorithm for aligning DNA sequences. Journal of Computational Biology 7: 203–214.", "https://doi.org/10.1089/10665270050081478"),
            r("blastp", "Altschul SF, Madden TL, Schäffer AA, et al. (1997) Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. Nucleic Acids Research 25: 3389–3402.", "https://doi.org/10.1093/nar/25.17.3389"),
        ],
    ),
    (
        "Taxon names (Matrix › Check names with Open Tree)",
        &[
            r("Open Tree of Life Taxonomy (OTT)", "Rees JA, Cranston K (2017) Automated assembly of a reference taxonomy for phylogenetic data synthesis. Biodiversity Data Journal 5: e12581.", "https://doi.org/10.3897/BDJ.5.e12581"),
            r("Open Tree of Life", "Hinchliff CE, Smith SA, Allman JF, et al. (2015) Synthesis of phylogeny and taxonomy into a comprehensive tree of life. Proceedings of the National Academy of Sciences 112: 12764–12769.", "https://doi.org/10.1073/pnas.1423041112"),
        ],
    ),
    (
        "Tree methods",
        &[
            r("Neighbor joining", "Saitou N, Nei M (1987) The neighbor-joining method: a new method for reconstructing phylogenetic trees. Molecular Biology and Evolution 4: 406–425.", "https://doi.org/10.1093/oxfordjournals.molbev.a040454"),
            r("The fast search DecentTree uses for neighbor joining and BIONJ", "Simonsen M, Mailund T, Pedersen CNS (2008) Rapid neighbour-joining. Lecture Notes in Computer Science 5251: 113–122.", "https://doi.org/10.1007/978-3-540-87361-7_10"),
            r("BIONJ", "Gascuel O (1997) BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data. Molecular Biology and Evolution 14: 685–695.", "https://doi.org/10.1093/oxfordjournals.molbev.a025808"),
            r("Unweighted neighbor joining", "Gascuel O (1997) Concerning the NJ algorithm and its unweighted version, UNJ. DIMACS Series in Discrete Mathematics and Theoretical Computer Science 37: 149–170.", "https://doi.org/10.1090/dimacs/037/09"),
            r("Bootstrap support", "Felsenstein J (1985) Confidence limits on phylogenies: an approach using the bootstrap. Evolution 39: 783–791.", "https://doi.org/10.1111/j.1558-5646.1985.tb00420.x"),
            r("Majority-rule consensus trees", "Margush T, McMorris FR (1981) Consensus n-trees. Bulletin of Mathematical Biology 43: 239–244.", "https://doi.org/10.1007/BF02459446"),
            r("Midpoint rooting", "Farris JS (1972) Estimating phylogenetic trees from distance matrices. The American Naturalist 106: 645–668.", "https://doi.org/10.1086/282802"),
        ],
    ),
    (
        "Distances",
        &[
            r("Jukes–Cantor, and equal rates for proteins", "Jukes TH, Cantor CR (1969) Evolution of protein molecules. In: Munro HN (ed.) Mammalian Protein Metabolism, pp. 21–132. Academic Press.", "https://doi.org/10.1016/B978-1-4832-3211-9.50009-7"),
            r("Kimura 2-parameter", "Kimura M (1980) A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences. Journal of Molecular Evolution 16: 111–120.", "https://doi.org/10.1007/BF01731581"),
            r("F84", "Kishino H, Hasegawa M (1989) Evaluation of the maximum likelihood estimate of the evolutionary tree topologies from DNA sequence data, and the branching order in Hominoidea. Journal of Molecular Evolution 29: 170–179.", "https://doi.org/10.1007/BF02100115"),
            r("F84", "Felsenstein J, Churchill GA (1996) A hidden Markov model approach to variation among sites in rate of evolution. Molecular Biology and Evolution 13: 93–104.", "https://doi.org/10.1093/oxfordjournals.molbev.a025575"),
            r("LogDet", "Lockhart PJ, Steel MA, Hendy MD, Penny D (1994) Recovering evolutionary trees under a more realistic model of sequence evolution. Molecular Biology and Evolution 11: 605–612.", "https://doi.org/10.1093/oxfordjournals.molbev.a040136"),
            r("Gamma rates across sites", "Jin L, Nei M (1990) Limitations of the evolutionary parsimony method of phylogenetic analysis. Molecular Biology and Evolution 7: 82–102.", "https://doi.org/10.1093/oxfordjournals.molbev.a040588"),
            r("Kimura's distance for proteins", "Kimura M (1983) The Neutral Theory of Molecular Evolution. Cambridge University Press.", "https://doi.org/10.1017/CBO9780511623486"),
            r("Poisson correction for proteins (Matrix › Distance matrix)", "Zuckerkandl E, Pauling L (1965) Evolutionary divergence and convergence in proteins. In: Bryson V, Vogel HJ (eds.) Evolving Genes and Proteins, pp. 97–166. Academic Press.", "https://doi.org/10.1016/B978-1-4832-2734-4.50017-6"),
        ],
    ),
    (
        "Sequences, colors and files",
        &[
            r("Ambiguity codes (consensus, matching, translation)", "Cornish-Bowden A (1985) Nomenclature for incompletely specified bases in nucleic acid sequences: recommendations 1984. Nucleic Acids Research 13: 3021–3030.", "https://doi.org/10.1093/nar/13.9.3021"),
            r("Genetic codes (translation)", "NCBI Taxonomy. The Genetic Codes.", "https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi"),
            r("Residue colors (Jalview's nucleotide and Zappo schemes)", "Waterhouse AM, Procter JB, Martin DMA, Clamp M, Barton GJ (2009) Jalview Version 2—a multiple sequence alignment editor and analysis workbench. Bioinformatics 25: 1189–1191.", "https://doi.org/10.1093/bioinformatics/btp033"),
            r("NEXUS format", "Maddison DR, Swofford DL, Maddison WP (1997) NEXUS: an extensible file format for systematic information. Systematic Biology 46: 590–621.", "https://doi.org/10.1093/sysbio/46.4.590"),
            r("MrBayes block in new NEXUS files", "Ronquist F, Teslenko M, van der Mark P, et al. (2012) MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. Systematic Biology 61: 539–542.", "https://doi.org/10.1093/sysbio/sys029"),
        ],
    ),
];

fn as_text() -> String {
    let mut s = String::new();
    for (title, list) in GROUPS {
        s += &format!("{}\n\n", title);
        for r in *list {
            s += &format!("{}\n{} {}\n\n", r.used, r.text, r.link);
        }
    }
    s
}

pub fn show(ctx: &Context, open: &mut bool) {
    let height = (ctx.screen_rect().height() - 140.0).clamp(160.0, 620.0);
    egui::Window::new("References").open(open).collapsible(false).resizable(true).default_size([680.0, height]).show(ctx, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label("Please cite the programs and methods you used.");
            if ui.button("Copy all").clicked() {
                ui.output_mut(|o| o.copied_text = as_text());
            }
        });
        ui.separator();
        egui::ScrollArea::vertical().max_height(height).auto_shrink([false, false]).show(ui, |ui| {
            for (title, list) in GROUPS {
                ui.add_space(4.0);
                ui.heading(*title);
                for r in *list {
                    ui.add_space(6.0);
                    ui.label(RichText::new(r.used).strong());
                    ui.label(r.text);
                    ui.hyperlink(r.link);
                }
                ui.add_space(8.0);
            }
            ui.label(RichText::new("The programs have their own licenses: see programs/README.md in Phloem's folder.").weak());
        });
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::programs::{Method, Model, Tool};

    #[test]
    fn everything_is_cited() {
        let all = as_text().to_lowercase();
        for t in Tool::ALL {
            assert!(all.contains(&t.name().to_lowercase()), "{}", t.name());
        }
        for m in Method::ALL {
            assert!(all.contains(&m.name().to_lowercase()), "{}", m.name());
        }
        for m in Model::DNA.into_iter().filter(|&m| m != Model::Difference) {
            assert!(all.contains(&m.name().to_lowercase()), "{}", m.name());
        }
    }
}
