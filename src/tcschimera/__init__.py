"""tcschimera — design chimeric two-component signalling constructs.

Junction definitions are pinned from published data (see
``data/crossover_definitions.json``): response-regulator crossover points from
Schmidl et al., Nat Chem Biol 15:690 (2019), and the mid-HAMP sensor-kinase
crossover from Peruzzi et al., PNAS 120:e2218610120 (2023).

The junction call is the part that can be wrong. Read the flags on every call
before ordering anything.
"""
__version__ = "0.2.0"

from . import (  # noqa: F401
    assembly,
    chimera,
    codon,
    crossovers,
    parts,
    report,
    soe,
)

__all__ = ["assembly", "chimera", "codon", "crossovers", "parts", "report",
           "soe", "__version__"]
