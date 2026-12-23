# Method portfolio, version 0.6.0

Twenty catalogue entries are not twenty independent algorithm families. Three entries remain explicitly restricted/non-original variants (M08, M09, M11); other numerical and domain specializations are documented below. Availability is not a source-conformance or privacy-equivalence certificate. Optional dependencies fail explicitly.

| ID | Method | API | Status and scope |
|---|---|---|---|
| M01 | MDAV für vollständige Patientenvektoren | `anonymize_trajectories(distance="euclidean"); anonymize_sdc(method="mdav")` | implemented_native_and_external: Common-grid patient vectors; explicit tail/tie conventions; naive inference not calibrated. |
| M02 | Zeitreihen-Mikroaggregation mit STS-Distanz | `anonymize_trajectories(distance="sts")` | implemented_equation_based: Common grid only; explicit terminal-group convention; no subject-specific irregular-grid claim. |
| M03 | V-MDAV | `anonymize_vmdav()` | implemented_with_explicit_tail_convention: Observed numeric vectors; minimum-member tail convention; original PDF retrieval incomplete. |
| M04 | RMD-Mikroaggregation | `anonymize_sdc(method="rmd")` | implemented_external_adapter: Patient vectors; dependency version recorded; full-curve k only. |
| M05 | PPPCA-Mikroaggregation | `anonymize_sdc(method="pppca")` | implemented_external_adapter: Patient vectors; dependency version recorded; numerical/model failures retained. |
| M06 | k-MM: graph-based minimum movement k-anonymization | `anonymize_kmm()` | implemented_exact_finite_milp: Original incidence constraints; full exact solver replaces divide/conquer approximation. Per-QID support, not complete-history k. |
| M07 | Longitudinal Data Anonymizer, LDA | `anonymize_sequence_clusters(method="lda")` | implemented_equation_based_with_conventions: Weighted alignment, modal MDAV and explicit terminal/tie rules; no bitwise author-code equivalence. |
| M08 | Longitudinal Optimal Lattice Anonymization, LOLA | `anonymize_lattice_sequences()` | implemented_restricted_variant: Complete-history finite lattice only; NOT original HHP population risk or all LOLA attack configurations. |
| M09 | HALT | `anonymize_hybrid_sequences(mode="halt")` | implemented_variant_not_original_algorithm: Exact bounded-knowledge oracle; greedy minimum-total-loss child selection. Original search conformance remains open. |
| M10 | Clustering-based Multidimensional Sequence Data Anonymization | `anonymize_sequence_clusters(method="agglomerative")` | implemented_equation_based_with_conventions: Multidimensional alignment and retained high-sensitive-event confidence; explicit cluster-cost/freezing conventions. |
| M11 | FCLA | `anonymize_hybrid_sequences(mode="fcla")` | implemented_variant_not_original_algorithm: Exact generalized-item oracle and relative beta bound. Different cluster/tie/search conventions; not original Algorithm 3. |
| M12 | TLKC-Privacy-Algorithmus | `event_cohort(); anonymize_tlkc()` | implemented_seq_specialization: Sequence-label knowledge only; exact finite pattern oracle; other time/background perspectives not implemented. |
| M13 | PRETSA | `anonymize_pretsa(method="pretsa")` | implemented_pinned_author_adapter: MIT Python optional dependencies; prefix support independently checked, annotation t-closeness author code only. |
| M14 | BF-PRETSA | `anonymize_pretsa(method="bf_pretsa")` | implemented_pinned_author_adapter: Same family; source errors fail closed; one-variant adapter compatibility fix documented. |
| M15 | PRETSA* | `anonymize_pretsa(method="pretsa_star")` | implemented_pinned_author_adapter: Same family; exponential search; annotation contract not patient DP. |
| M16 | Konstante zufällige Datumsverschiebung je Patient | `shift_timelines()` | implemented_weak_baseline: Temporal masking only, no comprehensive anonymity promise. |
| M17 | Shift and Truncate, SANT | `shift_timelines(window=...)` | implemented_one_shot_construction: Original repeated-update offset persistence is not provided; original zero-event import needs separate cohort representation. |
| M18 | FLIP | `anonymize_flip()` | implemented_numerical_model_variant: Stationary trend-zero spectral model; direct finite Fourier integration and AR extension; no finite-window privacy certification or DP. |
| M19 | Generalisierungsalgorithmus zu m-Invariance | `serial_release_state(); publish_serial_snapshot()` | implemented_serial_fixed_sensitive: Private state; immutable sensitive labels; counterfeits and auxiliary counts; public normalization/tie conventions. |
| M20 | Mondrian auf vollständigen Patientenrepräsentationen | `mondrian_patients()` | implemented_patient_vector_specialization: Strict numeric median partition; intervals remain intervals; no unprotected original payload or midpoint analysis. |
