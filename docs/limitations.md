# Limitations

1. **No physical-pair ground truth in dissociated scRNA-seq.**
   Predictions are prioritization scores, not demonstrated contacts.
2. **Weak labels are circular if used as biological evidence.**
   They are included only to test the pipeline and compare algorithms.
3. **Transcript abundance is not metabolic flux.**
   Enzyme activity, metabolite availability, compartmentation, and kinetics matter.
4. **Cell independence is false for pairwise combinations.**
   Biological replicate-aware validation and inference are mandatory.
5. **Gene sets are intentionally compact.**
   They must be reviewed against curated pathway resources and host-team knowledge.
6. **GSE186003 is developmental, not the internship's disease perturbation dataset.**
   It is useful because it is directly linked to the host team's published work.
