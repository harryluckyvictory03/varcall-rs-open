//! HaplotypeCaller arguments opened for tuning (local patch, not part of upstream variant-rs).
//!
//! Upstream accepts these GATK arguments only at their default value. Here each one is a process-wide setting
//! that `main` fills from the command line before any work starts; every use site reads it from [`get`].
//! When nothing is given, every value is GATK's default and the output is the same as upstream's.
//! Identity with GATK at non-default values is NOT validated upstream: check each against real GATK.

use std::sync::OnceLock;

#[derive(Clone, Debug)]
pub struct Tune {
    /// `--min-base-quality-score` (10): isActive pileup (`qual <= mbq` skipped), read-end clipping (mbq - 1),
    /// assembly graph (`qual >= mbq`)
    pub min_base_quality_score: u8,
    /// `--minimum-mapping-quality` (20): MappingQualityReadFilter, keeps `mapq >= value`
    pub minimum_mapping_quality: u8,
    /// `--active-probability-threshold` (0.002)
    pub active_probability_threshold: f64,
    /// `--min-assembly-region-size` (50)
    pub min_assembly_region_size: usize,
    /// `--max-assembly-region-size` (300)
    pub max_assembly_region_size: usize,
    /// `--assembly-region-padding` (100)
    pub assembly_region_padding: i64,
    /// `--min-dangling-branch-length` (4)
    pub min_dangling_branch_length: usize,
    /// `--heterozygosity` (0.001)
    pub heterozygosity: f64,
    /// `--indel-heterozygosity` (1.25E-4)
    pub indel_heterozygosity: f64,
    /// `--min-pruning` (2)
    pub min_pruning: i32,
    /// `--max-num-haplotypes-in-population` (128)
    pub max_num_haplotypes_in_population: usize,
    /// `--recover-all-dangling-branches` (false)
    pub recover_all_dangling_branches: bool,
    /// `--pcr-indel-model` (CONSERVATIVE)
    pub pcr_indel_model: hc_likelihood::PcrErrorModel,
    /// `--pair-hmm-gap-continuation-penalty` (10)
    pub pair_hmm_gap_continuation_penalty: u8,
    /// `--base-quality-score-threshold` (18)
    pub base_quality_score_threshold: u8,
    /// `--phred-scaled-global-read-mismapping-rate` (45)
    pub phred_scaled_global_read_mismapping_rate: i32,
    /// `--standard-min-confidence-threshold-for-calling` (30)
    pub standard_min_confidence_threshold_for_calling: f64,
    /// `--max-alternate-alleles` (6)
    pub max_alternate_alleles: usize,
    /// `--pairhmm-flavor avx512|avx2` (not a GATK argument): which of GATK's two native PairHMM kernels to reproduce.
    /// GATK picks by CPU: AVX-512 machines use an FMA kernel, others the AVX2 one; they round differently.
    pub pairhmm_flavor: hc_likelihood::cpu::Flavor,
}

pub const DEFAULT_HETEROZYGOSITY: f64 = 0.001;
pub const DEFAULT_INDEL_HETEROZYGOSITY: f64 = 1.25E-4;

impl Default for Tune {
    fn default() -> Self {
        Tune {
            min_base_quality_score: 10,
            minimum_mapping_quality: 20,
            active_probability_threshold: 0.002,
            min_assembly_region_size: 50,
            max_assembly_region_size: 300,
            assembly_region_padding: 100,
            min_dangling_branch_length: 4,
            heterozygosity: DEFAULT_HETEROZYGOSITY,
            indel_heterozygosity: DEFAULT_INDEL_HETEROZYGOSITY,
            min_pruning: 2,
            max_num_haplotypes_in_population: 128,
            recover_all_dangling_branches: false,
            pcr_indel_model: hc_likelihood::PcrErrorModel::Conservative,
            pair_hmm_gap_continuation_penalty: 10,
            base_quality_score_threshold: 18,
            phred_scaled_global_read_mismapping_rate: 45,
            standard_min_confidence_threshold_for_calling: 30.0,
            max_alternate_alleles: 6,
            pairhmm_flavor: hc_likelihood::cpu::Flavor::Avx512,
        }
    }
}

static TUNE: OnceLock<Tune> = OnceLock::new();

/// The settings of this run (GATK's defaults unless `set` was called).
#[inline]
pub fn get() -> &'static Tune {
    TUNE.get_or_init(Tune::default)
}

/// Called once by `main`, before any work starts.
pub fn set(t: Tune) {
    t.validate();
    if t.pairhmm_flavor != hc_likelihood::cpu::Flavor::Avx512 {
        hc_likelihood::cpu::set_run_flavor(t.pairhmm_flavor);
    }
    TUNE.set(t).expect("tune::set called twice (or after the first use)");
}

/// `--assembly-region-padding` of this run.
#[inline]
pub fn region_padding() -> i64 {
    get().assembly_region_padding
}

impl Tune {
    /// The checks GATK makes on these arguments (argument ranges and `Utils.validateArg` at the use sites).
    fn validate(&self) {
        assert!(self.assembly_region_padding >= 0, "--assembly-region-padding must be >= 0");
        assert!(self.min_assembly_region_size >= 1, "--min-assembly-region-size must be >= 1");
        assert!(self.max_assembly_region_size >= 1, "--max-assembly-region-size must be >= 1");
        // ActivityProfile.findBestCutSite: GATK throws when a full-size active region is cut and min > max
        assert!(self.min_assembly_region_size <= self.max_assembly_region_size, "--min-assembly-region-size must be <= --max-assembly-region-size (GATK fails on such a run)");
        assert!(self.active_probability_threshold >= 0.0 && self.active_probability_threshold <= 1.0, "--active-probability-threshold must be in [0, 1]");
        assert!(self.min_pruning >= 0, "--min-pruning must be >= 0");
        assert!(self.max_num_haplotypes_in_population >= 1, "--max-num-haplotypes-in-population must be >= 1");
        assert!(self.heterozygosity > 0.0 && self.indel_heterozygosity > 0.0, "heterozygosity values must be > 0");
        // PairHMMLikelihoodCalculationEngine: baseQualityScoreThreshold >= QualityUtils.MIN_USABLE_Q_SCORE (6)
        assert!(self.base_quality_score_threshold >= 6, "--base-quality-score-threshold must be >= 6");
        assert!(self.pair_hmm_gap_continuation_penalty <= 127, "--pair-hmm-gap-continuation-penalty must fit a Java byte");
        // 0 would make GATK's minTailQuality -1 (a signed byte); not representable here
        assert!((1..=127).contains(&self.min_base_quality_score), "--min-base-quality-score must be in 1..=127");
        assert!(self.max_alternate_alleles >= 1, "--max-alternate-alleles must be >= 1");
    }

    pub fn is_default_heterozygosity(&self) -> bool {
        self.heterozygosity == DEFAULT_HETEROZYGOSITY
    }

    /// `finalizeRegion`: `minTailQuality = minBaseQualityScore - 1`
    pub fn finalize_params(&self) -> hc_preproc::FinalizeParams {
        hc_preproc::FinalizeParams { min_tail_quality: self.min_base_quality_score - 1, ..Default::default() }
    }

    pub fn assembler_config(&self) -> hc_assembly::AssemblerConfig {
        hc_assembly::AssemblerConfig {
            max_num_haplotypes_in_population: self.max_num_haplotypes_in_population,
            min_prune_factor: self.min_pruning,
            min_base_quality_to_use_in_assembly: self.min_base_quality_score,
            recover_all_dangling_branches: self.recover_all_dangling_branches,
            min_dangling_branch_length: self.min_dangling_branch_length,
            ..Default::default()
        }
    }

    pub fn likelihood_params(&self) -> hc_likelihood::Params {
        hc_likelihood::Params {
            gcp: self.pair_hmm_gap_continuation_penalty,
            pcr_error_model: self.pcr_indel_model,
            base_quality_score_threshold: self.base_quality_score_threshold,
            phred_scaled_global_read_mismapping_rate: self.phred_scaled_global_read_mismapping_rate,
            ..Default::default()
        }
    }

    pub fn apply_to_engine(&self, e: &mut hc_genotype::EngineConfig, erc: bool) {
        // -ERC GVCF forces the calling confidence to -0.0 (HaplotypeCallerEngine.validateAndInitializeArgs)
        if !erc {
            e.standard_confidence_for_calling = self.standard_min_confidence_threshold_for_calling;
        }
        e.max_alternate_alleles = self.max_alternate_alleles;
        e.snp_heterozygosity = self.heterozygosity;
        e.indel_heterozygosity = self.indel_heterozygosity;
    }

    /// The genotype prior of `AlleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior` (ploidy 2):
    /// `logToLog10(binomialCoefficientLog(2, n) + logGamma(n + snpPseudocount) + logGamma(2 - n + refPseudocount))`
    /// with `refPseudocount = het / 0.01^2`, `snpPseudocount = het * refPseudocount`. Upstream ships these three
    /// numbers for het = 0.001 in `tables/gatk_tables.bin` (written by GATK's own classes).
    pub fn active_prior(het: f64) -> [f64; 3] {
        use hc_assembly::{fastmath, jmath};
        let ref_pseudo = het / jmath::pow(0.01, 2.0);
        let snp_pseudo = het * ref_pseudo;
        let log10_e = jmath::log10(std::f64::consts::E);
        let mut p = [0f64; 3];
        for (n, v) in p.iter_mut().enumerate() {
            // CombinatoricsUtils.binomialCoefficientLog(2, n): 0 for n = 0 and n = 2, FastMath.log(2) for n = 1
            let binom = if n == 1 { fastmath::log(2.0) } else { 0.0 };
            *v = (binom + fastmath::log_gamma(n as f64 + snp_pseudo) + fastmath::log_gamma((2 - n) as f64 + ref_pseudo)) * log10_e;
        }
        p
    }
}
