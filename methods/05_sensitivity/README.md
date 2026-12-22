# Annotation, replication and sensitivity analyses

| Question | Relevant sources |
| --- | --- |
| Which constituent proteins had a functional assignment? | [Member tracing](mag_v4/trace_members.py), [profile searches](mag_v4/anno_hmm.py), [annotation parsing](mag_v4/annotate_parse.py) and [manuscript checks](manuscript_checks) |
| How were arrangements compared across studies and clusters? | [Training panel](mag_v4/trainpanel.py), [training tests](../04_neighbourhoods/mag_v4/matched_train.py), [held-out validation](../07_statistics/mag_v4/validate.py) and [comparisons](../04_neighbourhoods/mag_v4/cross_validate.py) |
| How sensitive were the results to window width and control selection? | [Nested windows](arrangement_checks/radius.py), [alternative control sets](mag_v4/arms.py), [resampling](mag_v4/shuffle.cpp) and [contrasts](mag_v4/arm_contrasts.py) |
| How were individual arrangements checked? | [Locus selection](arrangement_checks/loci.py), [distances](arrangement_checks/distances.py), [regional comparisons](mag_v4/region_ani.py) and [table checks](arrangement_checks/verify_tables.py) |

The v4 reader also preserved exploratory sensitivity analyses and earlier panels. Their inclusion documents the analysis history. Only the comparisons specified in the manuscript contribute to the reported primary tests. [Tracing](tracing) contains the copies of two upstream scripts supplied with the manuscript audit. They share the v4 runtime and are not a second set of independent results. Functional annotation requires local models, reference libraries and member-level protein records.
