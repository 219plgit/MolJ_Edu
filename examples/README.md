# Examples

The fifteen built-in models are in `src/molecular_jigsaw/models/`; `moljigsaw list` names them and `moljigsaw pack NAME OUT` writes
their packs. `eif3_af3_interactions.csv` is the table of the seven interfaces of the eIF3 core found in all ten
AlphaFold 3 predictions, for

    moljigsaw from-table examples/eif3_af3_interactions.csv OUT --nucleus Prt1

For a structure, download for example https://files.rcsb.org/download/2HHB.cif and run

    moljigsaw from-structure 2HHB.cif OUT --names A=alpha1,B=beta1,C=alpha2,D=beta2
