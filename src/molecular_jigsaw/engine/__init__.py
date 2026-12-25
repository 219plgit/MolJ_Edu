"""The exact calculation of Protein Complex Jigsaw (PCJ), unchanged.

analyse.py and contacts.py are copies of src/pcjigsaw/analyse.py and src/pcjigsaw/contacts.py of
https://github.com/219plgit/protein-complex-jigsaw.  They are not edited here, and Molecular Jigsaw does not follow PCJ
releases: it carries this copy, a test compares the checksums with the values below, and the answer keys of the
models are held to their computed values by tests of its own.  The calculation can therefore change only when
Molecular Jigsaw itself is released again."""
ENGINE_SHA256 = {
    "analyse.py": "06d176af4ba02c3d88f253609c7422ea9410be2861598750ed2284af4f73df49",
    "contacts.py": "eb3539833664f9ccf8491b82a6cb7b149fe94b570b66938710862695ea1b9bba",
}
from .analyse import Model, analyse, symmetry, _Engine      # noqa: E402,F401
