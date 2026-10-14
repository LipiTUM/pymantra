#!/usr/bin/bash

skip_tnbc=false
skip_mic=false

while [ $# -gt 0 ]; do
    case $1 in
    --skip-tnbc)
        skip_tnbc=true
        ;;
    --skip-microbiome)
        skip_mic=true
        ;;
    *)
        echo "Invalid option: $1" >&2
        exit 1
        ;;
    esac
    shift
done

# run all analyses for the paper in a single call
cd "$(dirname "$0")" || exit 1

# static variables
OK="\033[0;32m"
FAIL="\033[0;31m"
SKIP="\033[0;33m"
NC="\033[0m"

echo "====="
echo "starting mantra experiments"
echo -e "=====\n"

# metabolome-only enrichment (TNBC)
if [ "$skip_tnbc" = true ]; then
    echo -e "${SKIP}Skipping metabolome (TNBC) analysis${NC}"
else
    echo "Running metabolome analysis..."
    if python3 pre_process_metabolome.py &&
        python3 generenate_metabolome_network.py &&
        python3 run_metabolome.py; then
        echo -e "${OK}Metabolome results computed${NC}"

        echo "Running reporting and baselines (Metabolome)..."
        python3 analysis_reporting_funnel.py Metabolome
        # reported = Supp. Table S2 (Fig. 2d)
        python3 analysis_baselines.py Metabolome \
            --patient-regex '^(.*)_[TN]$' --paired-only \
            --reported URIDK1 BPNT \
            ADK1 UTPATPT R00155 R00287 NDPK1 GMPR R00181 R08615 R00414 \
            R00589 HMR_0873 R05327 R00286 HMR_0863 HMR_0859 R04491 \
            GLCNACPT_L UGT1A1r R05804
        python3 analysis_null_calibration.py Metabolome --out-dir Metabolome \
            --patient-regex '^(.*)_[TN]$' --paired-only \
            --n-permutations 1000
    else
        echo -e "${FAIL}Metabolome analysis failed${NC}"
    fi
fi

# metabolome-microbiome enrichment (IBD)
if [ "$skip_mic" = true ]; then
    echo -e "\n${SKIP}Skipping metabolome-microbiome (IBD) analysis${NC}"
else
    echo -e "\nRunning metabolome-microbiome analysis..."
    if python3 pre_process_metabolome_microbiome.py &&
        python3 generenate_metabolome_microbiome_network.py &&
        python3 run_metabolome_microbiome.py &&
        python3 multiomics_downstream_analysis.py; then
        echo -e "${OK}Metabolome-Microbiome results computed${NC}"

        echo "Running reporting and baselines (MetabolomeMicrobiome)..."
        python3 analysis_reporting_funnel.py MetabolomeMicrobiome
        # reported = enrichment subgraph (enrichment_results.json)
        python3 analysis_baselines.py MetabolomeMicrobiome --reported GLUSy \
            TRPTA TYRTA R12055 LEUTA
        python3 analysis_null_calibration.py MetabolomeMicrobiome \
            --out-dir MetabolomeMicrobiome --n-permutations 1000

        python3 analysis_subgraph_connectivity.py \
            MetabolomeMicrobiome/metabolomics_network.pickle \
            MetabolomeMicrobiome/enrichment_results.json
    else
        echo -e "${FAIL}Metabolome-Microbiome analysis failed${NC}"
    fi
fi

# base rate tests
FRANZOSA_SD7="MetabolomeMicrobiome/41564_2018_306_MOESM9_ESM.xlsx"
if [ -f "$FRANZOSA_SD7" ]; then
    echo -e "\nRunning metagenomics base-rate analysis..."
    python3 analysis_metagenomics_baserate.py \
        --enzyme-data "$FRANZOSA_SD7" \
        --graph MetabolomeMicrobiome/metabolomics_network.pickle \
        --pvalue-column "q-val_CD-Control"
else
    echo -e "\n${SKIP}Skipping metagenomics base-rate analysis: " \
        "$FRANZOSA_SD7 not found${NC}"
fi

echo -e "\n====="
echo "mantra experiments finished"
echo "====="
