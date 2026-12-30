## Changes: 2026-06-26 (Add c-jet SFs and variations to 2025 correction)

Merge Request: [!5](https://gitlab.cern.ch/cms-analysis-corrections/BTV/Run3-25Prompt-Summer24-NanoAODv15/-/merge_requests/5)

We introduce b-tagging SFs for c jets (`hadronFlavour=4`) that were missing from the previously released SF corrections for 2025.
SFs for c jets are copy-pasted from b-jet SFs and with their systematic uncertainty inflated by a factor of 2 with respect to the systematic uncertainty for b jets (usual BTV recommendation).

After this patch, 2025 SFs will work for jets of any flavour: `hadronFlavour=0,4,5`.
