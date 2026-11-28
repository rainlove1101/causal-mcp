"""Data layer for GWAS summary statistics retrieval and caching."""

import hashlib
import json
import logging
from pathlib import Path
from typing import Optional, List, Dict, Any

logger = logging.getLogger(__name__)


class GWASMetadata:
    """Container for GWAS dataset metadata."""

    def __init__(self, id: str, trait: str, author: str, year: int,
                 sample_size: int, n_snp: int, population: str,
                 source: str, unit: str = "log odds", build: str = "GRCh37",
                 pmid: Optional[str] = None, url: Optional[str] = None,
                 category: Optional[str] = None, ontology: Optional[str] = None):
        self.id = id
        self.trait = trait
        self.author = author
        self.year = year
        self.sample_size = sample_size
        self.n_snp = n_snp
        self.population = population
        self.source = source
        self.unit = unit
        self.build = build
        self.pmid = pmid
        self.url = url
        self.category = category
        self.ontology = ontology

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id, "trait": self.trait, "author": self.author,
            "year": self.year, "sample_size": self.sample_size,
            "n_snp": self.n_snp, "population": self.population,
            "source": self.source, "unit": self.unit,
            "build": self.build, "pmid": self.pmid, "url": self.url,
            "category": self.category, "ontology": self.ontology,
        }


# Built-in curated catalog of widely-used GWAS datasets
# In production, this would be backed by IEU OpenGWAS API queries
WELL_KNOWN_GWAS: Dict[str, GWASMetadata] = {
    # Body Mass Index
    "ieu-a-2": GWASMetadata(
        id="ieu-a-2", trait="Body mass index", author="Locke et al.",
        year=2015, sample_size=339224, n_snp=2555510,
        population="European", source="ieu", unit="SD",
        pmid="25673413",
    ),
    "ieu-b-40": GWASMetadata(
        id="ieu-b-40", trait="Body mass index", author="Yengo et al.",
        year=2018, sample_size=681275, n_snp=2277808,
        population="European", source="ieu", unit="SD",
        pmid="30124842",
    ),
    # Coronary Heart Disease
    "ieu-a-7": GWASMetadata(
        id="ieu-a-7", trait="Coronary heart disease", author="CARDIoGRAMplusC4D",
        year=2015, sample_size=184305, n_snp=9472755,
        population="Mixed", source="ieu", unit="log odds",
        pmid="26343387",
    ),
    # Type 2 Diabetes
    "ieu-a-23": GWASMetadata(
        id="ieu-a-23", trait="Type 2 diabetes", author="Morris et al.",
        year=2012, sample_size=149821, n_snp=2542534,
        population="European", source="ieu", unit="log odds",
        pmid="22885922",
    ),
    # HDL Cholesterol
    "ieu-a-299": GWASMetadata(
        id="ieu-a-299", trait="HDL cholesterol", author="Willer et al.",
        year=2013, sample_size=188577, n_snp=2522925,
        population="Mixed", source="ieu", unit="SD",
        pmid="24097068",
    ),
    # LDL Cholesterol
    "ieu-a-300": GWASMetadata(
        id="ieu-a-300", trait="LDL cholesterol", author="Willer et al.",
        year=2013, sample_size=188577, n_snp=2521464,
        population="Mixed", source="ieu", unit="SD",
        pmid="24097068",
    ),
    # Triglycerides
    "ieu-a-302": GWASMetadata(
        id="ieu-a-302", trait="Triglycerides", author="Willer et al.",
        year=2013, sample_size=188577, n_snp=2530460,
        population="Mixed", source="ieu", unit="SD",
        pmid="24097068",
    ),
    # Height
    "ieu-a-89": GWASMetadata(
        id="ieu-a-89", trait="Height", author="Wood et al.",
        year=2014, sample_size=253288, n_snp=2550858,
        population="European", source="ieu", unit="SD",
        pmid="25282103",
    ),
    # Systolic Blood Pressure
    # NOTE: ieu-a-25 has been reassigned by OpenGWAS to "Type 2 diabetes"
    # (the original SBP GWAS at this ID is no longer available).
    # Use ieu-b-38 instead for SBP analyses.
    "ieu-b-38": GWASMetadata(
        id="ieu-b-38", trait="Systolic blood pressure", author="UK Biobank",
        year=2018, sample_size=461880, n_snp=9851867,
        population="European", source="ieu", unit="mmHg",
        pmid="30487518",
    ),
    # Type 2 Diabetes (formerly labelled as SBP — ID reassigned by OpenGWAS)
    "ieu-a-25": GWASMetadata(
        id="ieu-a-25", trait="Type 2 diabetes", author="International Consortium",
        year=2011, sample_size=201529, n_snp=2559344,
        population="European", source="ieu", unit="log odds",
        pmid="21909110",
    ),
    # Smoking Initiation
    "ieu-b-25": GWASMetadata(
        id="ieu-b-25", trait="Smoking initiation", author="Liu et al.",
        year=2019, sample_size=1232091, n_snp=6654450,
        population="European", source="ieu", unit="log odds",
        pmid="30643251",
    ),
    # Alcohol consumption
    "ieu-b-73": GWASMetadata(
        id="ieu-b-73", trait="Alcohol consumption", author="Liu et al.",
        year=2019, sample_size=941280, n_snp=6654450,
        population="European", source="ieu", unit="SD",
        pmid="30643251",
    ),
    # C-reactive protein
    "ieu-a-794": GWASMetadata(
        id="ieu-a-794", trait="C-reactive protein", author="Ligthart et al.",
        year=2018, sample_size=204402, n_snp=10223583,
        population="European", source="ieu", unit="SD",
        pmid="30388399",
    ),
    # Rheumatoid arthritis
    "ieu-a-31": GWASMetadata(
        id="ieu-a-31", trait="Rheumatoid arthritis", author="Okada et al.",
        year=2014, sample_size=103638, n_snp=8434570,
        population="Mixed", source="ieu", unit="log odds",
        pmid="24390342",
    ),
    # Atrial Fibrillation
    "ieu-a-97": GWASMetadata(
        id="ieu-a-97", trait="Atrial fibrillation", author="Christophersen et al.",
        year=2017, sample_size=537409, n_snp=8048563,
        population="Mixed", source="ieu", unit="log odds",
        pmid="28416818",
    ),
    # Alzheimer's disease
    "ieu-a-66": GWASMetadata(
        id="ieu-a-66", trait="Alzheimer's disease", author="Lambert et al.",
        year=2013, sample_size=74046, n_snp=7054882,
        population="European", source="ieu", unit="log odds",
        pmid="24162737",
    ),
}


def search_gwas(
    trait_keyword: str,
    source_filter: str = "all",
    population: str = "all",
    min_sample_size: int = 0,
    max_results: int = 20,
) -> List[Dict[str, Any]]:
    """Search for GWAS datasets matching the given criteria.

    In production, this would query IEU OpenGWAS API.
    For now, uses the curated catalog.
    """
    keyword_lower = trait_keyword.lower().strip()
    results = []

    for gwas in WELL_KNOWN_GWAS.values():
        # Keyword match
        if keyword_lower not in gwas.trait.lower():
            # Also check for common abbreviations
            kw_map = {
                "bmi": "body mass index",
                "t2d": "type 2 diabetes",
                "hdl": "hdl cholesterol",
                "ldl": "ldl cholesterol",
                "cad": "coronary",
                "chd": "coronary",
                "sbp": "systolic blood pressure",
                "af": "atrial fibrillation",
                "ra": "rheumatoid arthritis",
                "crp": "c-reactive protein",
            }
            expanded = kw_map.get(keyword_lower, "")
            if not expanded or expanded not in gwas.trait.lower():
                continue

        # Source filter
        if source_filter != "all" and gwas.source != source_filter:
            continue

        # Population filter
        if population != "all" and population.upper() not in gwas.population.upper() and "Mixed" not in gwas.population:
            continue

        # Sample size filter
        if gwas.sample_size < min_sample_size:
            continue

        results.append(gwas.to_dict())

    # Sort by sample size descending (larger studies preferred)
    results.sort(key=lambda x: x["sample_size"], reverse=True)

    return results[:max_results]


class GWASDataCache:
    """Local cache for downloaded GWAS summary statistics."""

    def __init__(self, cache_dir: str):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

    def _cache_key(self, gwas_id: str) -> str:
        """Generate a hash-based cache key."""
        return hashlib.sha256(gwas_id.encode()).hexdigest()[:16]

    def has_cache(self, gwas_id: str) -> bool:
        """Check if GWAS data is cached locally."""
        key = self._cache_key(gwas_id)
        return (self.cache_dir / f"{key}.parquet").exists()

    def get_cache_path(self, gwas_id: str) -> Path:
        """Get the cache file path."""
        return self.cache_dir / f"{self._cache_key(gwas_id)}.parquet"

    def get_metadata_path(self, gwas_id: str) -> Path:
        """Get the metadata JSON file path."""
        return self.cache_dir / f"{self._cache_key(gwas_id)}_meta.json"

    def save_gwas_data(self, gwas_id: str, data, metadata: Dict[str, Any]):
        """Save GWAS data and metadata to cache."""
        import pandas as pd
        if not isinstance(data, pd.DataFrame):
            data = pd.DataFrame(data)
        from .source_metadata import with_source_metadata
        data = with_source_metadata(data, metadata)
        cache_path = self.get_cache_path(gwas_id)
        data.to_parquet(cache_path, index=False)

        meta_path = self.get_metadata_path(gwas_id)
        with open(meta_path, 'w') as f:
            json.dump(metadata, f, indent=2)

        logger.info(f"Cached GWAS {gwas_id} at {cache_path}")

    def load_gwas_data(self, gwas_id: str):
        """Load GWAS data from cache."""
        import pandas as pd
        cache_path = self.get_cache_path(gwas_id)
        if not cache_path.exists():
            raise FileNotFoundError(f"No cache for GWAS {gwas_id}")
        from .source_metadata import with_source_metadata
        metadata = self.load_metadata(gwas_id) if self.get_metadata_path(gwas_id).exists() else None
        return with_source_metadata(pd.read_parquet(cache_path), metadata)

    def load_metadata(self, gwas_id: str) -> Dict[str, Any]:
        """Load GWAS metadata from cache."""
        meta_path = self.get_metadata_path(gwas_id)
        if not meta_path.exists():
            raise FileNotFoundError(f"No metadata for GWAS {gwas_id}")
        with open(meta_path, 'r') as f:
            return json.load(f)
