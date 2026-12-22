# Class-specific CA screening and benchmarking

The revisions are successive evidence layers. Counts from the directories overlap. Use the final candidate decisions from the matching release when reconstructing the neighbourhood analysis.

| Stage | Read first | Role |
| --- | --- | --- |
| Initial screening | [Profile search](profiles/scan_s1_models.py), [hit filtering](profiles/filter_s1_hmm_hits.py) | Model preparation, candidate search and earlier route-specific decisions |
| Reference evidence | [Competition](anchor_v2/match.py), [holdout](anchor_v2/holdout.py) | Reference comparison, activity evidence, domain and structural checks |
| Anchor review | [Features](anchor_v3/features.py), [jackknife](anchor_v3/jackknife.py), [member review](anchor_v3/member_jk.py) | Control panels, reference dependence and member-level review |
| Revised decisions | [β panel](anchor_v31/beta_panel.py), [η and δ](anchor_v31/eta_delta.py), [placement](anchor_v31/place.py), [resolution](anchor_v31/resolve.py) | Group-specific criteria, additional searches and evidence reconciliation |
| Supporting structural analysis | [Structural checks](structural_checks) | Pocket and path calculations using local structures and external tools |

These sources come from the original screening, v2, v3 and v3.1 archives and the structural analysis supplement. They require local protein and domain libraries, assay panels, profile files, reference annotations and earlier releases. The v3 [additional reference check](anchor_v3/additional.py) reads the record named `NcoCA` from `controls/NcoCA.faa`. The optional [native search](anchor_v31/eta_native.py) expects a separate runner providing `search_backend`. Its implementation was not present in these archives. Candidate labels do not establish catalytic activity.
