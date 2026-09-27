"""Curated, compact mouse metabolic signatures for an interpretable prototype.

These signatures are hypotheses/features, not a definitive metabolic knowledge base.
Production analyses should replace/extend them with host-team validated pathway resources.
"""
PATHWAYS = {
    "glycolysis": ["Hk1","Hk2","Gpi1","Pfkm","Aldoa","Gapdh","Pgk1","Eno1","Pkm","Ldha"],
    "lactate_transport": ["Slc16a1","Slc16a3","Slc16a7"],
    "glucose_transport": ["Slc2a1","Slc2a3"],
    "glutamate_uptake": ["Slc1a2","Slc1a3"],
    "glutamine_cycle": ["Glul","Gls","Gls2"],
    "tca_cycle": ["Cs","Aco2","Idh3a","Ogdh","Suclg1","Sdha","Fh1","Mdh2"],
    "oxphos": ["Ndufs1","Ndufv1","Sdha","Uqcrc1","Cox4i1","Atp5f1a"],
}

ASTRO_EXPORT = ["Ldha","Slc16a1","Slc16a3","Glul","Slc1a2","Slc1a3"]
NEURON_USE = ["Slc16a7","Ldhb","Gls","Slc2a3","Mdh2","Cox4i1"]
