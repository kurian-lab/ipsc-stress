# ipsc_stress


### ReCo for read counting 

https://github.com/KaulichLab/ReCo

Cutadapt 2.8 and Bowtie2 2.3.0 

```bash
## ReCo enviroment
conda create -n reco38 -c conda-forge pip
conda activate reco38
pip install git+https://github.com/MaWeffm/reco.git#egg=reco

conda create -n reco_tools -c conda-forge -c bioconda \
    python=3.6 cutadapt=2.8 bowtie2=2.3.0


## Cutadapt and Bowtie2 enviroment
conda activate reco_tools

cutadapt --version
bowtie2 --version

conda activate reco38

## Merge enviroments
for tool in cutadapt bowtie2 bowtie2-build bowtie2-inspect; do

cat > "$CONDA_PREFIX/bin/$tool" <<EOF
#!/bin/bash
exec "$CONDA_EXE" run --no-capture-output -n reco_tools $tool "\$@"
EOF

chmod +x "$CONDA_PREFIX/bin/$tool"

done

## Install ReCo requirements
wget -O reco_requirements.txt https://raw.githubusercontent.com/KaulichLab/ReCo/refs/heads/master/requirements.txt

python -m pip install -r reco_requirements.txt

## Checks
python --version
cutadapt --version
bowtie2 --version
bowtie2-build --version
python -c "import reco; print(reco.__version__)"
python -m pip check
```

#### Get read counts

Run Slurm job

```bash
sbatch reco_counts.sbatch
```

### Pergamon timepoints

All project timepoint identifiers use `pulse_1`, `pulse_2`, and `end_point`, including annotations, folders, filenames, sample-sheet entries, count-table headers, and comparison metadata. WT vs SA spans all three timepoints; comparisons involving CO stop at `pulse_2` because the sample sheet lists no CO sample for `end_point`.

The shared source FASTQ filenames outside this project (for example `1A1_R1_001.fastq.gz`) are unchanged; `sample_sheet.csv` maps them to the renamed samples. Existing ReCo PNG/PDF reports retain their original embedded annotations, but their filenames and archive member names use the new identifiers.

Run the DrugZ shell scripts with pandas 2 (verified with 2.0.3); the current upstream script fails with pandas 3.

