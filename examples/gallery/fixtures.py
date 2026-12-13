"""Build the gallery's synthetic data without touching NumPy's global state.

Use a local RandomState for each original seed block. The legacy generator and
draw order keep the inputs identical to the published examples.
"""

from typing import NamedTuple

import numpy as np
import pandas as pd


def _add_hits(rng, p_values, counts, min_exponent):
    """Place a random number of hits with p-values up to 1e-8."""
    count = rng.randint(*counts)
    indices = rng.choice(len(p_values), count, replace=False)
    p_values[indices] = 10 ** rng.uniform(min_exponent, -8, count)
    return indices


def _chromosome(chrom, positions, p_values) -> pd.DataFrame:
    return pd.DataFrame({"chr": str(chrom), "pos": positions, "p_value": p_values})


def miami() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Shared signals on chromosomes 6 and 11 and a discovery-only signal on 17."""
    rng = np.random.RandomState(789)
    discovery, replication = [], []
    for chrom in range(1, 23):
        size = rng.randint(200, 400)
        positions = np.sort(rng.randint(1_000_000, 200_000_000, size))
        top = rng.uniform(0, 1, size)
        bottom = rng.uniform(0, 1, size)
        if chrom in (6, 11):
            hits = _add_hits(rng, top, (5, 10), -15)
            bottom[hits] = 10 ** rng.uniform(-10, -6, len(hits))
        elif chrom == 17:
            _add_hits(rng, top, (3, 6), -12)
        discovery.append(_chromosome(chrom, positions, top))
        replication.append(_chromosome(chrom, positions, bottom))
    return pd.concat(discovery, ignore_index=True), pd.concat(
        replication, ignore_index=True
    )


def manhattan() -> pd.DataFrame:
    rng = np.random.RandomState(42)
    frames = []
    for chrom in range(1, 23):
        size = rng.randint(300, 600)
        positions = np.sort(rng.randint(1_000_000, 200_000_000, size))
        p_values = rng.uniform(0, 1, size)
        if chrom in (6, 11, 17):
            _add_hits(rng, p_values, (5, 15), -12)
        frames.append(_chromosome(chrom, positions, p_values))
    return pd.concat(frames, ignore_index=True)


def qq() -> pd.DataFrame:
    rng = np.random.RandomState(42)
    p_values = rng.uniform(0, 1, 5000)
    p_values[:50] = 10 ** rng.uniform(-10, -5, 50)
    return pd.DataFrame({"p_value": p_values})


def manhattan_stacked() -> tuple[list[pd.DataFrame], list[str]]:
    rng = np.random.RandomState(123)
    labels = ["Discovery Cohort", "Replication Cohort", "Meta-analysis"]
    cohorts = []
    for cohort in range(len(labels)):
        frames = []
        for chrom in range(1, 23):
            size = rng.randint(200, 400)
            positions = np.sort(rng.randint(1_000_000, 200_000_000, size))
            p_values = rng.uniform(0, 1, size)
            if chrom == 6:
                _add_hits(rng, p_values, (3, 8), -15)
            elif chrom == 11 and cohort >= 1:
                _add_hits(rng, p_values, (2, 5), -12)
            elif chrom == 17 and cohort == 2:
                _add_hits(rng, p_values, (2, 4), -10)
            frames.append(_chromosome(chrom, positions, p_values))
        cohorts.append(pd.concat(frames, ignore_index=True))
    return cohorts, labels


def canine() -> pd.DataFrame:
    rng = np.random.RandomState(456)
    frames = []
    for chrom in (*range(1, 39), "X"):
        size = rng.randint(150, 300)
        positions = np.sort(rng.randint(1_000_000, 120_000_000, size))
        p_values = rng.uniform(0, 1, size)
        if chrom == 9:
            _add_hits(rng, p_values, (4, 8), -12)
        elif chrom == 26:
            _add_hits(rng, p_values, (3, 6), -10)
        frames.append(_chromosome(chrom, positions, p_values))
    return pd.concat(frames, ignore_index=True)


def ld_heatmap() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Draw a block-structured LD matrix, then its matching regional GWAS."""
    rng = np.random.RandomState(42)
    size = 20
    ids = [f"rs{i}" for i in range(size)]
    matrix = np.eye(size)
    for i in range(size):
        for j in range(i + 1, size):
            dist = j - i
            if dist <= 5:
                r2 = 0.9 * np.exp(-dist / 3) + rng.uniform(-0.1, 0.1)
            elif dist <= 10:
                r2 = 0.4 * np.exp(-dist / 6) + rng.uniform(-0.05, 0.05)
            else:
                r2 = rng.uniform(0, 0.1)
            matrix[i, j] = matrix[j, i] = np.clip(r2, 0, 1)

    gwas = pd.DataFrame(
        {
            "chr": 1,
            "pos": np.sort(rng.randint(1_000_000, 2_000_000, size)),
            "p_value": 10 ** rng.uniform(-10, -1, size),
            "rs": ids,
            "ld_r2": 0.9 * np.exp(-np.abs(np.arange(size) - 5) / 3),
        }
    )
    gwas.loc[5, ["p_value", "ld_r2"]] = [1e-12, 1.0]
    return pd.DataFrame(matrix, index=ids, columns=ids), gwas


def _p_values(rng, positions, center, *, radius=100_000, strength=8.0, decay=30_000):
    """Draw background p-values only for positions outside the peak."""
    values = np.empty(len(positions))
    for i, pos in enumerate(positions):
        distance = abs(pos - center)
        if distance < radius:
            values[i] = 10 ** -(strength * np.exp(-distance / decay))
        else:
            values[i] = rng.uniform(0.01, 1)
    return values


def _ld_values(rng, positions, lead):
    values = []
    for pos in positions:
        distance = abs(pos - lead)
        if distance == 0:
            r2 = 1.0
        elif distance < 50_000:
            r2 = 0.9 * np.exp(-distance / 20_000) + rng.uniform(-0.1, 0.1)
        elif distance < 150_000:
            r2 = 0.5 * np.exp(-distance / 50_000) + rng.uniform(-0.1, 0.1)
        else:
            r2 = rng.uniform(0, 0.2)
        values.append(r2)
    return np.clip(values, 0, 1)


def colocalization() -> tuple[pd.DataFrame, pd.DataFrame]:
    """GWAS and eQTL signals with overlapping peaks and correlated effects."""
    rng = np.random.RandomState(42)
    positions = np.sort(rng.randint(1_000_000, 2_000_000, 100))
    ids = [f"rs{i + 100}" for i in range(len(positions))]
    gwas_p = _p_values(rng, positions, 1_500_000, strength=10.0)
    eqtl_p = _p_values(rng, positions, 1_500_000, radius=80_000, decay=25_000)
    ld = _ld_values(rng, positions, 1_500_000)
    effects = rng.normal(0.3, 0.1, len(positions))
    slopes = effects * rng.uniform(0.8, 1.2, len(positions))
    gwas = pd.DataFrame(
        {"pos": positions, "p": gwas_p, "rs": ids, "ld_r2": ld, "beta": effects}
    )
    eqtl = pd.DataFrame({"pos": positions, "p": eqtl_p, "rs": ids, "slope": slopes})
    return gwas, eqtl


class RegionalData(NamedTuple):
    gwas: pd.DataFrame
    recombination: pd.DataFrame
    secondary: pd.DataFrame
    finemapping: pd.DataFrame


def _association(rng, start, end, lead):
    positions = np.sort(rng.randint(start, end, 500))
    positions[250] = lead
    return pd.DataFrame(
        {
            "chr": 1,
            "pos": positions,
            "p_value": _p_values(rng, positions, lead),
            "rs": [f"rs{i}" for i in range(len(positions))],
            "ld_r2": _ld_values(rng, positions, lead),
        }
    )


def regional() -> RegionalData:
    """Build all four frames in their original order, independent of plot order."""
    rng = np.random.RandomState(42)
    gwas = _association(rng, 1_000_000, 2_000_000, 1_500_000)
    recombination = _association(rng, 12_000_000, 14_000_000, 13_000_000)

    # Fine mapping also used the positions with the second lead inserted.
    secondary = gwas.copy()
    secondary.loc[350, "pos"] = 1_700_000
    positions = secondary["pos"].to_numpy()
    secondary["p_value"] = _p_values(
        rng, positions, 1_700_000, radius=80_000, strength=6.0, decay=25_000
    )
    secondary["ld_r2"] = _ld_values(rng, positions, 1_700_000)
    return RegionalData(gwas, recombination, secondary, _finemapping(rng, positions))


def _finemapping(rng, positions) -> pd.DataFrame:
    """Two independent credible sets with low background inclusion probabilities."""
    pip = np.zeros(len(positions))
    cs = np.zeros(len(positions), dtype=int)
    members = 0
    for i, pos in enumerate(positions):
        dist = abs(pos - 1_500_000)
        if i == 250:
            pip[i], cs[i] = 0.89, 1
            members += 1
        elif dist < 15_000 and members < 5:
            pip[i] = max(0.02, 0.15 * np.exp(-dist / 5_000) + rng.uniform(0, 0.03))
            cs[i] = 1
            members += 1
        elif dist < 50_000:
            pip[i] = rng.uniform(0, 0.01)

    nearest = np.argmin(np.abs(positions - 1_300_000))
    pip[nearest], cs[nearest] = 0.72, 2
    members = 1
    for i, pos in enumerate(positions):
        if i == nearest:
            continue
        dist = abs(pos - 1_300_000)
        if dist < 20_000 and members < 4:
            pip[i] = max(0.02, 0.12 * np.exp(-dist / 8_000) + rng.uniform(0, 0.02))
            cs[i] = 2
            members += 1
        elif dist < 60_000:
            pip[i] = rng.uniform(0, 0.008)

    background = pip == 0
    pip[background] = rng.uniform(0, 0.002, background.sum())
    return pd.DataFrame(
        {
            "chr": 1,
            "pos": positions,
            "pip": pip,
            "cs": cs,
            "rs": [f"rs{i}" for i in range(len(positions))],
        }
    )


def regional_annotations() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Overlapping transcripts and exons in the base region."""
    genes = pd.DataFrame(
        [
            ("1", 1_050_000, 1_280_000, "ABCB1", "+"),
            ("1", 1_250_000, 1_420_000, "ADAM7", "-"),
            ("1", 1_400_000, 1_560_000, "SLC25A", "+"),
            ("1", 1_520_000, 1_680_000, "PDGFA", "-"),
            ("1", 1_700_000, 1_820_000, "TP53", "+"),
            ("1", 1_850_000, 1_960_000, "WRAP73", "-"),
        ],
        columns=("chr", "start", "end", "gene_name", "strand"),
    )
    exons = pd.DataFrame(
        [
            ("1", 1_055_000, 1_075_000, "ABCB1"),
            ("1", 1_100_000, 1_125_000, "ABCB1"),
            ("1", 1_160_000, 1_185_000, "ABCB1"),
            ("1", 1_220_000, 1_245_000, "ABCB1"),
            ("1", 1_260_000, 1_280_000, "ABCB1"),
            ("1", 1_255_000, 1_280_000, "ADAM7"),
            ("1", 1_300_000, 1_330_000, "ADAM7"),
            ("1", 1_360_000, 1_390_000, "ADAM7"),
            ("1", 1_400_000, 1_420_000, "ADAM7"),
            ("1", 1_405_000, 1_430_000, "SLC25A"),
            ("1", 1_450_000, 1_475_000, "SLC25A"),
            ("1", 1_500_000, 1_525_000, "SLC25A"),
            ("1", 1_540_000, 1_560_000, "SLC25A"),
            ("1", 1_525_000, 1_555_000, "PDGFA"),
            ("1", 1_590_000, 1_620_000, "PDGFA"),
            ("1", 1_650_000, 1_680_000, "PDGFA"),
            ("1", 1_705_000, 1_725_000, "TP53"),
            ("1", 1_740_000, 1_765_000, "TP53"),
            ("1", 1_780_000, 1_800_000, "TP53"),
            ("1", 1_800_000, 1_820_000, "TP53"),
            ("1", 1_855_000, 1_885_000, "WRAP73"),
            ("1", 1_920_000, 1_955_000, "WRAP73"),
        ],
        columns=("chr", "start", "end", "gene_name"),
    )
    return genes, exons


def recombination_annotations() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Transcripts in the interval covered by the canine recombination map."""
    genes = pd.DataFrame(
        [
            ("1", 12_050_000, 12_550_000, "BRCA1", "+"),
            ("1", 12_400_000, 12_700_000, "NBR2", "-"),
            ("1", 12_700_000, 12_850_000, "RND2", "+"),
            ("1", 12_900_000, 13_250_000, "CNTNAP1", "-"),
            ("1", 13_200_000, 13_500_000, "EZH1", "+"),
            ("1", 13_550_000, 13_850_000, "NAGLU", "-"),
        ],
        columns=("chr", "start", "end", "gene_name", "strand"),
    )
    exons = pd.DataFrame(
        [
            ("1", 12_050_000, 12_065_000, "BRCA1"),
            ("1", 12_120_000, 12_135_000, "BRCA1"),
            ("1", 12_200_000, 12_220_000, "BRCA1"),
            ("1", 12_300_000, 12_320_000, "BRCA1"),
            ("1", 12_420_000, 12_440_000, "BRCA1"),
            ("1", 12_510_000, 12_535_000, "BRCA1"),
            ("1", 12_400_000, 12_420_000, "NBR2"),
            ("1", 12_500_000, 12_520_000, "NBR2"),
            ("1", 12_590_000, 12_610_000, "NBR2"),
            ("1", 12_670_000, 12_695_000, "NBR2"),
            ("1", 12_705_000, 12_720_000, "RND2"),
            ("1", 12_770_000, 12_790_000, "RND2"),
            ("1", 12_830_000, 12_850_000, "RND2"),
            ("1", 12_905_000, 12_925_000, "CNTNAP1"),
            ("1", 13_000_000, 13_020_000, "CNTNAP1"),
            ("1", 13_080_000, 13_100_000, "CNTNAP1"),
            ("1", 13_160_000, 13_180_000, "CNTNAP1"),
            ("1", 13_220_000, 13_245_000, "CNTNAP1"),
            ("1", 13_205_000, 13_225_000, "EZH1"),
            ("1", 13_300_000, 13_325_000, "EZH1"),
            ("1", 13_400_000, 13_425_000, "EZH1"),
            ("1", 13_475_000, 13_500_000, "EZH1"),
            ("1", 13_560_000, 13_585_000, "NAGLU"),
            ("1", 13_670_000, 13_695_000, "NAGLU"),
            ("1", 13_750_000, 13_775_000, "NAGLU"),
            ("1", 13_820_000, 13_850_000, "NAGLU"),
        ],
        columns=("chr", "start", "end", "gene_name"),
    )
    return genes, exons


def eqtl() -> pd.DataFrame:
    """Two adjacent genes with the strongest signal at the GWAS peak."""
    return pd.DataFrame(
        [
            (1, 1_410_000, 0.0005, "SLC25A", 0.18),
            (1, 1_435_000, 8e-06, "SLC25A", 0.25),
            (1, 1_460_000, 2e-08, "SLC25A", 0.38),
            (1, 1_485_000, 5e-12, "SLC25A", 0.52),
            (1, 1_500_000, 1e-15, "SLC25A", 0.65),
            (1, 1_515_000, 3e-10, "SLC25A", 0.48),
            (1, 1_530_000, 1e-06, "SLC25A", 0.32),
            (1, 1_545_000, 0.0005, "SLC25A", 0.15),
            (1, 1_560_000, 0.01, "SLC25A", 0.08),
            (1, 1_590_000, 0.001, "PDGFA", -0.22),
            (1, 1_620_000, 0.05, "PDGFA", -0.15),
            (1, 1_660_000, 0.2, "PDGFA", -0.08),
        ],
        columns=("chr", "pos", "p_value", "gene", "effect_size"),
    )


def phewas() -> pd.DataFrame:
    """One variant with effects across six trait categories."""
    return pd.DataFrame(
        [
            ("Height", 1e-12, "Anthropometric"),
            ("BMI", 0.15, "Anthropometric"),
            ("Weight", 1e-06, "Anthropometric"),
            ("Waist circumference", 0.08, "Anthropometric"),
            ("Hip circumference", 0.25, "Anthropometric"),
            ("Type 2 Diabetes", 5e-45, "Metabolic"),
            ("Fasting Glucose", 2e-28, "Metabolic"),
            ("HbA1c", 8e-22, "Metabolic"),
            ("HOMA-IR", 1e-18, "Metabolic"),
            ("Fasting Insulin", 5e-15, "Metabolic"),
            ("Proinsulin", 3e-10, "Metabolic"),
            ("Coronary Artery Disease", 2e-08, "Cardiovascular"),
            ("Myocardial Infarction", 5e-06, "Cardiovascular"),
            ("Stroke", 0.02, "Cardiovascular"),
            ("Atrial Fibrillation", 0.35, "Cardiovascular"),
            ("Heart Rate", 0.18, "Cardiovascular"),
            ("HDL Cholesterol", 1e-10, "Lipids"),
            ("LDL Cholesterol", 0.08, "Lipids"),
            ("Total Cholesterol", 0.15, "Lipids"),
            ("Triglycerides", 0.0005, "Lipids"),
            ("Systolic BP", 0.005, "Blood Pressure"),
            ("Diastolic BP", 0.02, "Blood Pressure"),
            ("Pulse Pressure", 0.08, "Blood Pressure"),
            ("eGFR", 0.12, "Other"),
            ("Urate", 0.45, "Other"),
            ("CRP", 0.03, "Other"),
            ("Vitamin D", 0.68, "Other"),
        ],
        columns=("phenotype", "p_value", "category"),
    )


def forest() -> pd.DataFrame:
    """Six studies with odds ratios and a combined estimate."""
    return pd.DataFrame(
        [
            ("DIAGRAM (EUR)", 1.35, 1.28, 1.43, 22),
            ("AGEN (EAS)", 1.28, 1.18, 1.39, 18),
            ("SIGMA (AMR)", 1.42, 1.22, 1.65, 8),
            ("UK Biobank", 1.31, 1.26, 1.36, 28),
            ("FinnGen", 1.38, 1.25, 1.52, 12),
            ("PAGE (Multi-ethnic)", 1.25, 1.12, 1.4, 12),
            ("Combined Meta-analysis", 1.33, 1.29, 1.37, 100),
        ],
        columns=("study", "effect", "ci_lower", "ci_upper", "weight"),
    )
