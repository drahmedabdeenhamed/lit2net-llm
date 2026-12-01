# Literature search for the 'Evidence before this study' panel

Run: 2026-11-12 (PubMed E-utilities, esearch; publication dates 2018/01/01-2026/11/12; no language restriction; sort = relevance).
Note: this is not the extraction corpus query (that one is in Methods: inhibitor* AND (receptor OR kinase OR enzyme), downloaded 2025-12-17, file data/inhibitor_query_12172025.medline).

| Query | Search string | Articles |
|---|---|---|
| A. LLM AND repurposing | `("large language model*"[tiab] OR "LLM"[tiab] OR "LLMs"[tiab] OR "GPT"[tiab] OR "ChatGPT"[tiab] OR "generative AI"[tiab]) AND ("drug repurposing"[tiab] OR "drug repositioning"[tiab])` | 90 |
| B. A AND breast cancer | `("large language model*"[tiab] OR "LLM"[tiab] OR "LLMs"[tiab] OR "GPT"[tiab] OR "ChatGPT"[tiab] OR "generative AI"[tiab]) AND ("drug repurposing"[tiab] OR "drug repositioning"[tiab]) AND ("breast cancer"[tiab] OR "breast neoplasms"[MeSH])` | 0 |
| C. A AND combinations | `("large language model*"[tiab] OR "LLM"[tiab] OR "LLMs"[tiab] OR "GPT"[tiab] OR "ChatGPT"[tiab] OR "generative AI"[tiab]) AND ("drug repurposing"[tiab] OR "drug repositioning"[tiab]) AND ("drug combination*"[tiab] OR "combination therap*"[tiab] OR "combinatorial"[tiab])` | 1 |
| D. network methods AND repurposing AND breast cancer | `("network medicine"[tiab] OR "network-based"[tiab] OR "network pharmacology"[tiab]) AND ("drug repurposing"[tiab] OR "drug repositioning"[tiab]) AND ("breast cancer"[tiab] OR "breast neoplasms"[MeSH])` | 21 |

## Titles reviewed (25 most relevant of query A)

- PMID 42424436 (2026): Autonomous biomedical research with an artificial intelligence agent.
- PMID 40501924 (2025): Biomni: A General-Purpose Biomedical AI Agent.
- PMID 38886470 (2024): Multi role ChatGPT framework for transforming medical data analysis.
- PMID 38782169 (2024): Enhancing the coverage of SemRep using a relation classification approach.
- PMID 38789178 (2024): Application of artificial intelligence and machine learning in drug repurposing.
- PMID 42019500 (2026): A generative AI framework unifies human multi-omics to model aging, metabolic health, and intervention response.
- PMID 41435370 (2025): Antidepressant and Antipsychotic Drug Use and Cancer Risk: Protocol for an Overview of Systematic Reviews and Meta-Analyses.
- PMID 41827693 (2026): GARD: Genomic Data-Based Drug Repurposing in Head and Neck Cancer with Large Language Model Validation.
- PMID 41056561 (2025): Large Language Model-Enhanced Drug Repositioning Knowledge Extraction via Long Chain-of-Thought: Development and Evaluation Study.
- PMID 41887499 (2026): AI agents in drug discovery: applications and case studies.
- PMID 40949928 (2024): MedGraphNet: Leveraging Multi-Relational Graph Neural Networks and Text Knowledge for Biomedical Predictions.
- PMID 40293950 (2025): Inferring Drug-Gene Relationships in Cancer Using Literature-Augmented Large Language Models.
- PMID 39467455 (2024): Drug repurposing in status epilepticus.
- PMID 38238871 (2024): AI in the repurposing of potential herbs for filariasis therapy.
- PMID 38409350 (2024): Leveraging generative AI to prioritize drug repurposing candidates for Alzheimer's disease with real-world clinical validation.
- PMID 39905466 (2025): Improving drug repositioning with negative data labeling using large language models.
- PMID 38580746 (2024): Scientific figures interpreted by ChatGPT: strengths in plot recognition and limits in color perception.
- PMID 42364829 (2026): Artificial Intelligence in drug discovery and development: current landscape, challenges, and future perspectives.
- PMID 38323891 (2024): Exploring the Promise and Challenges of Artificial Intelligence in Biomedical Research and Clinical Practice.
- PMID 37904927 (2023): Bioinformatics Illustrations Decoded by ChatGPT: The Good, The Bad, and The Ugly.
- PMID 40251288 (2025): DrugGen enhances drug discovery with large language models and reinforcement learning.
- PMID 39379930 (2024): DrugReAlign: a multisource prompt framework for drug repurposing based on large language models.
- PMID 39148849 (2024): Foundational model aided automatic high-throughput drug screening using self-controlled cohort study.
- PMID 39005357 (2024): Alzheimer's Disease Knowledge Graph Enhances Knowledge Discovery and Disease Prediction.
- PMID 42292930 (2026): Viral Sentry AI-Automated zoonotic surveillance and drug repurposing agent.

Summary used in the panel: none of query A addressed breast cancer (B = 0); one, a survey, addressed combinations (C); network-based breast cancer repurposing D.

## Update 2026-11-13
- Rerun script: `code/evidence/prior_work_search.py` (counts and all PMIDs/titles in `prior_work_search/`). Rerun reproduced A=90, B=0, C=1, D=21; top 25 of A identical to the list above.
- Correction: the single C hit (PMID 42348386, Zhai et al. 2026, gene-disease association survey) matched only on "combinatorial space"; it does not address drug combinations. Panel now says "none addressed drug combinations or breast cancer."
- Added Odongo et al. 2024 (BioData Min 17:5; PMID 38378612; from the LeapSpace/Scopus export of 2026-05-25, item 51) to the Introduction: network-based drug combinations for luminal A breast cancer. Not caught by query D (no "repurposing/repositioning" in title/abstract).
