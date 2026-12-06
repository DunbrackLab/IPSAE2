"""Public, in-memory scoring API for one predicted model."""
from collections.abc import Sequence
from dataclasses import dataclass, field
from math import isfinite
from os import PathLike, fspath
from pathlib import Path
from typing import Literal

import pandas as pd

from .contacts import MoleculeGeometry, prepare_geometry
from .readers import ModelData, load_model
from .scores import calculate_scores

PathInput = str | PathLike[str]


@dataclass
class IPSAEResult:
    """Unrounded chain-pair scores and the model data they were computed from."""

    chain_pairs: pd.DataFrame
    model: ModelData = field(repr=False)
    _geometry: dict[str, MoleculeGeometry] = field(repr=False)

    @property
    def output_stem(self) -> Path:
        coords = Path(self.model.files[1])
        stem = coords.with_suffix("")
        return stem.with_suffix("") if coords.name.lower().endswith(".pdb.gz") else stem

    def get_score(
        self,
        chain1: str,
        chain2: str,
        metric: Literal["ipSAE", "ipTM"] = "ipSAE",
        score_type: Literal["summary", "asym", "max"] = "summary",
        *,
        mol1: str | None = None,
        mol2: str | None = None,
    ) -> float | None:
        """Return the summary, ordered (aligned to scored), or maximum score.

        For mixed-type pairs, the ipSAE2 summary need not be the maximum.
        Specify ``mol1``/``mol2`` when region rows share chain labels.
        An undefined score returns None; a missing pair raises KeyError.
        """
        if metric.lower() == "ipsae":
            summary, col12, col21 = "ipsae", "ipsae12", "ipsae21"
        elif metric.lower() == "iptm":
            summary, col12, col21 = "iptm", "native_iptm12", "native_iptm21"
        else:
            raise ValueError(f"Unknown metric {metric!r}; use ipSAE or ipTM")
        if score_type not in ("summary", "asym", "max"):
            raise ValueError(f"Unknown score type {score_type!r}; use summary, asym, or max")

        pairs = self.chain_pairs
        forward = pairs.chn1.eq(chain1) & pairs.chn2.eq(chain2)
        reverse = pairs.chn1.eq(chain2) & pairs.chn2.eq(chain1)
        if mol1 is not None:
            forward &= pairs.mol1.eq(mol1)
            reverse &= pairs.mol2.eq(mol1)
        if mol2 is not None:
            forward &= pairs.mol2.eq(mol2)
            reverse &= pairs.mol1.eq(mol2)
        matching = pairs.loc[forward | reverse]
        if matching.empty:
            raise KeyError(f"No reported scores for {chain1!r} / {chain2!r}")
        if len(matching) > 1 or (score_type == "asym" and (forward & reverse).any()):
            raise ValueError(f"Ambiguous pair or direction for {chain1!r} / {chain2!r}; specify mol1 and mol2")
        row = matching.iloc[0]
        if score_type == "asym":
            value = row[col12 if forward.any() else col21]
        elif score_type == "max" and summary == "ipsae":
            return max((float(row[c]) for c in (col12, col21) if pd.notna(row[c])), default=None)
        else:
            value = row[summary]
        return float(value) if pd.notna(value) else None

    def write_outputs(self, output_file: PathInput | None = None) -> dict[str, Path]:
        """Write the same score TSV as the CLI and return its path as ``scores``."""
        path = Path(output_file) if output_file is not None else Path(f"{self.output_stem}_ipsae.tsv")
        _formatted_scores(self.chain_pairs).to_csv(path, sep="\t", index=False, na_rep="NA")
        return {"scores": path}

    def to_csv(self, csv_path: PathInput | None = None) -> Path:
        """Write the unrounded score table to CSV and return its path."""
        path = Path(csv_path) if csv_path is not None else Path(f"{self.output_stem}_ipsae.csv")
        self.chain_pairs.to_csv(path, index=False, na_rep="NA")
        return path


def _formatted_scores(scores: pd.DataFrame) -> pd.DataFrame:
    """Retain 6-place ipSAE; compact native ipTM; 3-place PAE and d0."""
    out = scores.copy()
    styles = {'iptm': '#.3g', 'native_iptm12': '#.3g', 'native_iptm21': '#.3g',
              'ipsae': '.6f', 'ipsae12': '.6f', 'ipsae21': '.6f',
              'iPAE12': '.3f', 'iPAE21': '.3f', 'd0_12': '.3f', 'd0_21': '.3f'}
    for col, spec in styles.items():
        if col in out:
            out[col] = out[col].apply(
                lambda value: format(float(value), spec) if pd.notna(value) else 'NA')
    return out


def _validate_scoring_options(
    pae_cutoff: float,
    contact_cutoff: float,
    fixed_d0: float,
    protein_min_d0: float,
    protein_fixed_d0: float | None,
) -> None:
    values: tuple[float, ...] = (pae_cutoff, contact_cutoff, fixed_d0, protein_min_d0)
    if protein_fixed_d0 is not None:
        values += (protein_fixed_d0,)
    if not all(isfinite(value) and value > 0 for value in values):
        raise ValueError("Cutoffs and d0 values must be positive and finite")


def score_interactions(
    pae_file: PathInput,
    structure_file: PathInput,
    confidence_file: PathInput | None = None,
    *,
    pae_key: str = "pae",
    pae_cutoff: float = 10.0,
    contact_cutoff: float = 5.0,
    fixed_d0: float = 2.0,
    protein_min_d0: float = 2.0,
    protein_fixed_d0: float | None = None,
    all_pairs: bool = False,
    groups: Sequence[str] = (),
    regions: Sequence[str] = (),
    verbose: bool = False,
) -> IPSAEResult:
    """Score one prediction without writing files.

    Inputs may be paths or strings. Scoring options use the same units and
    defaults as the CLI; ``groups`` and ``regions`` take its specification
    strings. The PAE and structure must describe the same token order.
    """
    _validate_scoring_options(pae_cutoff, contact_cutoff, fixed_d0, protein_min_d0, protein_fixed_d0)
    files = [fspath(pae_file), fspath(structure_file)]
    if confidence_file is not None:
        files.append(fspath(confidence_file))
    data = load_model(files, pae_key=pae_key, verbose=verbose)
    geometry = prepare_geometry(data.atoms)
    scores = calculate_scores(data.pae, data.tokens, geometry, data.native,
                              pae_cutoff=pae_cutoff, contact_cutoff=contact_cutoff,
                              fixed_d0=fixed_d0, protein_min_d0=protein_min_d0,
                              protein_fixed_d0=protein_fixed_d0, all_pairs=all_pairs,
                              groups=groups, regions=regions)
    return IPSAEResult(scores, data, geometry)
