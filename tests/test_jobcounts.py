import subprocess as sp
import pytest
from ruamel.yaml import YAML
import pandas as pd

GENOME = "ftp://ftp.ensembl.org/pub/release-93/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna_sm.primary_assembly.fa.gz"
GTF = "ftp://ftp.ensembl.org/pub/release-93/gtf/mus_musculus/Mus_musculus.GRCm38.93.gtf.gz"
RMSK = "http://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/rmsk.txt.gz"
SPIKEINGENOME = "ftp://ftp.ensembl.org/pub/release-79/fasta/drosophila_melanogaster/dna/Drosophila_melanogaster.BDGP6.dna_sm.toplevel.fa.gz"
SPIKEINGTF = "ftp://ftp.ensembl.org/pub/release-96/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.22.96.gtf.gz"
SMKOPTS = " --dryrun "


def parseSpOut(_s) -> int:
    """
    parse subprocess run output.
    Take stdout, split, and take the 'jobnumber' field.
    The jobnumber field is assumed to be the list entry after 'total'
    Returns as int.
    """
    for i in range(len(_s.stdout.split()) - 1):
        if "total" in _s.stdout.split()[i]:
            return int(_s.stdout.split()[i + 1])
    return 0


def createTestData(fp, samples=9) -> None:
    yaml = YAML()
    yaml.boolean_representation = ["False", "True"]
    # single end folder
    (fp / "SE").mkdir()
    # paired end folder
    (fp / "PE").mkdir()
    # bam input folder
    (fp / "bam_input" / "filtered_bam").mkdir(parents=True)
    (fp / "bam_input" / "split_bam").mkdir(parents=True)
    (fp / "bam_input" / "Sambamba").mkdir(parents=True)
    (fp / "bam_input" / "deepTools_qc" / "bamPEFragmentSize").mkdir(parents=True)
    (
        fp
        / "bam_input"
        / "deepTools_qc"
        / "bamPEFragmentSize"
        / "fragmentSize.metric.tsv"
    ).touch()
    (fp / "bam_input" / "bamCoverage").mkdir(parents=True)
    (fp / "bam_input" / "split_deepTools_qc" / "multiBamSummary").mkdir(parents=True)
    (fp / "bam_input" / "split_deepTools_qc" / "bamPEFragmentSize").mkdir(parents=True)
    (
        fp
        / "bam_input"
        / "split_deepTools_qc"
        / "bamPEFragmentSize"
        / "host.fragmentSize.metric.tsv"
    ).touch()
    # allelic bam input folder
    (fp / "allelic_bam_input" / "filtered_bam").mkdir(parents=True)
    (fp / "allelic_bam_input" / "allelic_bams").mkdir(parents=True)
    (fp / "allelic_bam_input" / "split_bam").mkdir(parents=True)
    (fp / "allelic_bam_input" / "deepTools_qc" / "bamPEFragmentSize").mkdir(
        parents=True
    )
    (
        fp
        / "allelic_bam_input"
        / "deepTools_qc"
        / "bamPEFragmentSize"
        / "fragmentSize.metric.tsv"
    ).touch()
    (fp / "allelic_bam_input" / "split_deepTools_qc" / "multiBamSummary").mkdir(
        parents=True
    )
    (
        fp
        / "allelic_bam_input"
        / "split_deepTools_qc"
        / "multiBamSummary"
        / "spikein.scaling_factors.txt"
    ).touch()
    (fp / "allelic_bam_input" / "split_deepTools_qc" / "bamPEFragmentSize").mkdir(
        parents=True
    )
    (
        fp
        / "allelic_bam_input"
        / "split_deepTools_qc"
        / "bamPEFragmentSize"
        / "host.fragmentSize.metric.tsv"
    ).touch()
    (fp / "allelic_bam_input" / "Sambamba").mkdir(parents=True)
    (fp / "allelic_bam_input" / "bamCoverage" / "allele_specific").mkdir(parents=True)

    (fp / "ref").mkdir()
    (fp / "ref" / "genes.gtf").touch()
    with open(fp / "ref" / "genome.fa", "w") as f:
        f.write(">1\n")
        f.write("AAAAA\n")
        f.write(">2_spikein\n")
        f.write("TTTTT\n")
    with open(fp / "ref" / "genome.fa.fai", "w") as f:
        f.write("1\5\n")
        f.write("2_spikein\t5\n")
    (fp / "ref" / "rmsk.txt").touch()
    (fp / "ref" / "rmsk.gtf").touch()
    (fp / "ref" / "genes.bed").touch()
    (fp / "ref" / "genes.slop.gtf").touch()
    (fp / "ref" / "spikein_genes.gtf").touch()
    (fp / "ref" / "genome.2bit").touch()
    (fp / "ref" / "splicesites.txt").touch()
    (fp / "ref" / "rar.bed").touch()
    (fp / "ref" / "decoys.txt").touch()
    (fp / "ref" / "cDNA_introns.joint.t2g").touch()
    (fp / "ref" / "genes.t2g").touch()

    (fp / "allelic_input" / "Ngenome").mkdir(parents=True)
    (fp / "allelic_input" / "file.vcf.gz").touch()
    (fp / "allelic_input" / "file.vcf.gz.tbi").touch()
    (fp / "allelic_input" / "snpfile.txt").touch()

    # (fp / 'bam_input'/ 'spikein_size_factors.txt').touch()

    # samples
    for s in range(samples):
        sample = s + 1
        # SE
        (fp / "SE" / f"sample{sample}_R1.fastq.gz").touch()

        # PE
        (fp / "PE" / f"sample{sample}_R1.fastq.gz").touch()
        (fp / "PE" / f"sample{sample}_R2.fastq.gz").touch()

        # bam_input
        (fp / "bam_input" / f"sample{sample}.bam").touch()
        (fp / "bam_input" / "filtered_bam" / f"sample{sample}.filtered.bam").touch()
        (fp / "bam_input" / "filtered_bam" / f"sample{sample}.filtered.bam.bai").touch()
        (fp / "bam_input" / "Sambamba" / f"sample{sample}.flagstat.txt").touch()
        (
            fp
            / "bam_input"
            / "bamCoverage"
            / f"sample{sample}.filtered.seq_depth_norm.bw"
        ).touch()
        (
            fp
            / "bam_input"
            / "bamCoverage"
            / f"sample{sample}.host_scaled.BYspikein.bw"
        ).touch()
        (fp / "bam_input" / "split_bam" / f"sample{sample}_host.bam").touch()
        (fp / "bam_input" / "split_bam" / f"sample{sample}_host.bam.bai").touch()

        # allelic_bams
        (fp / "allelic_bam_input" / f"sample{sample}.bam").touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.genome1.sorted.bam"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.genome1.sorted.bam.bai"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.genome2.sorted.bam"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.genome2.sorted.bam.bai"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.allele_flagged.sorted.bam"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.allele_flagged.sorted.bam.bai"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.unassigned.sorted.bam"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "allelic_bams"
            / f"sample{sample}.unassigned.sorted.bam.bai"
        ).touch()
        (
            fp / "allelic_bam_input" / "filtered_bam" / f"sample{sample}.filtered.bam"
        ).touch()
        (
            fp
            / "allelic_bam_input"
            / "filtered_bam"
            / f"sample{sample}.filtered.bam.bai"
        ).touch()
        (fp / "allelic_bam_input" / "split_bam" / f"sample{sample}_host.bam").touch()
        (
            fp / "allelic_bam_input" / "split_bam" / f"sample{sample}_host.bam.bai"
        ).touch()
        (fp / "allelic_bam_input" / "Sambamba" / f"sample{sample}.flagstat.txt").touch()
        (
            fp
            / "allelic_bam_input"
            / "bamCoverage"
            / "allele_specific"
            / f"sample{sample}.genome1.seq_depth_norm.bw"
        ).touch()

    # Create organism.yaml
    orgyaml = {
        "genome_size": 2652783500,
        "genome_fasta": (fp / "ref" / "genome.fa").as_posix(),
        "genome_index": (fp / "ref" / "genome.fa.fai").as_posix(),
        "genome_2bit": (fp / "ref" / "genome.2bit").as_posix(),
        "bowtie2_index": (fp / "ref" / "genome").as_posix(),
        "hisat2_index": (fp / "ref" / "genome").as_posix(),
        "bwa_index": (fp / "ref" / "genome.fa").as_posix(),
        "bwa_mem2_index": (fp / "ref" / "genome.fa").as_posix(),
        "bwameth_index": (fp / "ref" / "genome.fa").as_posix(),
        "bwameth2_index": (fp / "ref" / "genome.fa").as_posix(),
        "known_splicesites": (fp / "ref" / "splicesites.txt").as_posix(),
        "star_index": (fp / "ref").as_posix(),
        "salmon_index": (fp / "ref").as_posix(),
        "salmon_velocity_index": (fp / "ref").as_posix(),
        "t2g_velocity": (fp / "ref" / "cDNA_introns.joint.t2g").as_posix(),
        "genes_bed": (fp / "ref" / "genes.bed").as_posix(),
        "genes_gtf": (fp / "ref" / "genes.gtf").as_posix(),
        "genes_t2g": (fp / "ref" / "genes.t2g").as_posix(),
        "spikein_genes_gtf": (fp / "ref" / "spikein_genes.gtf").as_posix(),
        "extended_coding_regions_gtf": (fp / "ref" / "genes.slop.gtf").as_posix(),
        "blacklist_bed": (fp / "ref" / "rar.bed").as_posix(),
        "spikein_blacklist_bed": "",
        "ignoreForNormalization": "MT X Y",
        "rmsk_file": (fp / "ref" / "rmsk.txt").as_posix(),
        "rmsk_gtf": (fp / "ref" / "rmsk.gtf").as_posix(),
        "tesmall_db": (fp / "ref" / "TEsmall").as_posix(),
        "tesmall_genome": "mm10",
    }
    with open(fp / "org.yaml", "w") as of:
        yaml.dump(orgyaml, of)

    # create test samplesheet
    pd.DataFrame(
        [
            ["sample1", "Control"],
            ["sample2", "Control"],
            ["sample4", "Treatment"],
            ["sample5", "Treatment"],
        ],
        columns=["name", "condition"],
    ).to_csv(fp / "sampleSheet.tsv", sep="\t", index=False)

    # create multicomp samplesheet
    pd.DataFrame(
        [
            ["sample1", "Control", "All"],
            ["sample2", "Control", "All"],
            ["sample3", "Treatment", "Group1"],
            ["sample4", "Treatment", "Group1"],
            ["sample5", "Treatment", "Group2"],
            ["sample6", "Treatment", "Group2"],
        ],
        columns=["name", "condition", "group"],
    ).to_csv(fp / "sampleSheet_mc.tsv", sep="\t", index=False)

    # create size factors file for --fromBAM usage
    pd.DataFrame(
        [
            ["sample1", "1"],
            ["sample2", "1"],
            ["sample3", "1"],
            ["sample4", "1"],
            ["sample5", "1"],
            ["sample6", "1"],
            ["sample7", "1"],
            ["sample8", "1"],
            ["sample9", "1"],
        ],
        columns=["sample", "scaleFactor"],
    ).to_csv(fp / "bam_input" / "spikein_size_factors.txt", sep="\t", index=False)

    # create size factors file for -d usage
    pd.DataFrame(
        [
            ["sample1", "1"],
            ["sample2", "1"],
            ["sample3", "1"],
            ["sample4", "1"],
            ["sample5", "1"],
            ["sample6", "1"],
            ["sample7", "1"],
            ["sample8", "1"],
            ["sample9", "1"],
        ],
        columns=["sample", "scaleFactor"],
    ).to_csv(
        fp
        / "bam_input"
        / "split_deepTools_qc"
        / "multiBamSummary"
        / "spikein.scaling_factors.txt",
        sep="\t",
        index=False,
    )

    # create size factors file for -d usage with allelic_bam_input
    pd.DataFrame(
        [
            ["sample1", "1"],
            ["sample2", "1"],
            ["sample3", "1"],
            ["sample4", "1"],
            ["sample5", "1"],
            ["sample6", "1"],
            ["sample7", "1"],
            ["sample8", "1"],
            ["sample9", "1"],
        ],
        columns=["sample", "scaleFactor"],
    ).to_csv(
        fp
        / "allelic_bam_input"
        / "split_deepTools_qc"
        / "multiBamSummary"
        / "spikein.scaling_factors.txt",
        sep="\t",
        index=False,
    )

    # ChIP sample_config
    chip_dict = {
        "chip_dict": {
            "sample1": {"control": "sample7", "broad": False},
            "sample2": {"control": "sample7", "broad": False},
            "sample3": {"control": "sample8", "broad": False},
            "sample4": {"control": "sample8", "broad": False},
            "sample5": {"control": "sample9", "broad": False},
            "sample6": {"control": "sample9", "broad": False},
        }
    }
    with open(fp / "chipdict.yaml", "w") as f:
        yaml.dump(chip_dict, f)

    chip_dict_broad = {
        "chip_dict": {
            "sample1": {"control": "sample7", "broad": True},
            "sample2": {"control": "sample7", "broad": True},
            "sample3": {"control": "sample8", "broad": True},
            "sample4": {"control": "sample8", "broad": True},
            "sample5": {"control": "sample9", "broad": True},
            "sample6": {"control": "sample9", "broad": True},
        }
    }
    with open(fp / "chipdict_broad.yaml", "w") as f:
        yaml.dump(chip_dict_broad, f)

    chip_dict_no_control = {
        "chip_dict": {
            "sample1": {"control": None, "broad": False},
            "sample2": {"control": None, "broad": False},
            "sample3": {"control": None, "broad": False},
            "sample4": {"control": None, "broad": False},
            "sample5": {"control": None, "broad": False},
            "sample6": {"control": None, "broad": False},
        }
    }
    with open(fp / "chipdict_noControl.yaml", "w") as f:
        yaml.dump(chip_dict_no_control, f)

    chip_dict_simple = {
        "chip_dict": {
            "sample1": {"control": "sample3", "broad": False},
            "sample2": {"control": "sample3", "broad": False},
            "sample4": {"control": "sample6", "broad": False},
            "sample5": {"control": "sample6", "broad": False},
        }
    }
    with open(fp / "chipdict_simple.yaml", "w") as f:
        yaml.dump(chip_dict_simple, f)


@pytest.fixture(scope="session")
def ifs(tmp_path_factory):
    fp = tmp_path_factory.mktemp("data")
    createTestData(fp)
    return fp


class TestmakePairs:
    def test_default(self, ifs):
        ci = [
            "makePairs",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            ifs / "org.yaml",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1,strain2",
            "--snakemakeOptions",
            SMKOPTS,
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 176

    def test_dag(self, ifs):
        ci = [
            "makePairs",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--DAG",
            ifs / "org.yaml",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1,strain2",
            "--snakemakeOptions",
            SMKOPTS,
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 176


class TestCreateindices:
    def test_default(self, ifs):
        ci = [
            "createIndices",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--genome",
            GENOME,
            "--gtf",
            GTF,
            "genome",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 21

    def test_rmsk(self, ifs):
        ci = [
            "createIndices",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--genome",
            GENOME,
            "--gtf",
            GTF,
            "genome",
            "--rmskURL",
            RMSK,
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 23

    def test_DAG(self, ifs):
        ci = [
            "createIndices",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--genome",
            GENOME,
            "--gtf",
            GTF,
            "genome",
            "--rmskURL",
            RMSK,
            "--DAG",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 23

    def test_spikein(self, ifs):
        ci = [
            "createIndices",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--genome",
            GENOME,
            "--gtf",
            GTF,
            "genome",
            "--rmskURL",
            RMSK,
            "--DAG",
            "--spikeinGtfURL",
            SPIKEINGTF,
            "--spikeinGenomeURL",
            SPIKEINGENOME,
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 28

    def test_tesmall(self, ifs):
        ci = [
            "createIndices",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--genome",
            GENOME,
            "--gtf",
            GTF,
            "genome",
            "--tesmall",
            "--tesmallGenome",
            "mm10",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 45

    def test_tesmall_DAG(self, ifs):
        ci = [
            "createIndices",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--genome",
            GENOME,
            "--gtf",
            GTF,
            "genome",
            "--tesmall",
            "--tesmallGenome",
            "mm10",
            "--DAG",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 45


class TestDNAmapping:
    def test_default(self, ifs):
        # PE
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 143

    def test_properPairs(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
            "--mapq",
            "20",
            "--dedup",
            "--properPairs",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 152

    def test_bcExtract(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
            "--mapq",
            "20",
            "--dedup",
            "--properPairs",
            "--bcExtract",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 143

    def test_UMIDedup(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
            "--mapq",
            "20",
            "--UMIDedup",
            "--properPairs",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 161

    def test_UMIDedupbcExtract(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
            "--mapq",
            "20",
            "--UMIDedup",
            "--properPairs",
            "--bcExtract",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 152

    def test_DAG(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--DAG",
            "--trim",
            "--mapq",
            "20",
            "--UMIDedup",
            "--properPairs",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 161

    def test_bwa(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--DAG",
            "--trim",
            "--aligner",
            "bwa",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 152

    def test_bwa2(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--DAG",
            "--trim",
            "--aligner",
            "bwa-mem2",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 152

    def test_se(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 125

    def test_seproperPairs(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
            "--mapq",
            "20",
            "--dedup",
            "--properPairs",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 134

    def test_allelic_2strains(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1,strain2",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 143

    def test_whatshap_allelic(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "allelic-whatshap",
            "--phasedVcf",
            ifs / "allelic_input" / "file.vcf.gz",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 184

    def test_spikein(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--useSpikeInForNorm",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 182

    def test_whatshap_allelic_spikein(self, ifs):
        ci = [
            "DNAmapping",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--useSpikeInForNorm",
            "-m",
            "allelic-whatshap",
            "--phasedVcf",
            ifs / "allelic_input" / "file.vcf.gz",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 241


class TestChIPseq:
    def test_default(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 54

    def test_repquant_samplesheet_seacr(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "SEACR",
            "--repQuant",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 82

    def test_nosamplesheet(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 32

    def test_nosamplesheet_genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 35

    def test_broad(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_broad.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 54

    def test_broad_histoneHMM(self, ifs):
        ci = [
            "ChIPseq",
            "--peakCaller",
            "histoneHMM",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_broad.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 72

    def test_genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 56

    def test_seacr(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "SEACR",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 72

    def test_seacr_spikein(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "SEACR",
            "--useSpikeInForNorm",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 50

    def test_SE(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--singleEnd",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 54

    def test_l2ratio(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--bigWigType",
            "log2ratio",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 48

    def test_default_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 33

    def test_genrich_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 32

    def test_seacr_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "SEACR",
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 45

    def test_seacr_spikein_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "SEACR",
            "--useSpikeInForNorm",
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 31

    def test_frombam(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 94

    def test_frombam_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 61

    def test_spikein(self, ifs):
        ci = [
            "ChIPseq",
            "--useSpikeInForNorm",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 41

    def test_spikein_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "--useSpikeInForNorm",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 25

    def test_spikeinfrombam(self, ifs):
        ci = [
            "ChIPseq",
            "--useSpikeInForNorm",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "split_bam",
            "--bamExt",
            "_host.bam",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--spikeinSizeFactorsFile",
            ifs / "bam_input" / "spikein_size_factors.txt",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 69

    def test_allelic(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "allelic_bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_simple.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 34

    def test_allelic_spikein(self, ifs):
        ci = [
            "ChIPseq",
            "--useSpikeInForNorm",
            "-d",
            ifs / "allelic_bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_simple.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 26

    def test_multicomp(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 76

    def test_multicomp_genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 82

    def test_multicomp_broad(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_broad.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 76

    def test_multicomp_broad_histoneHMM(self, ifs):
        ci = [
            "ChIPseq",
            "--peakCaller",
            "histoneHMM",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_broad.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 94

    def test_multicomp_fromBam(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 116

    def test_multicomp_fromBam_Genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 122

    def test_multicomp_spikein(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 61

    def test_multicomp_spikein_genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 67

    def test_multicomp_spikein_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 41

    def test_multicomp_spikein_noInput_Genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 44

    def test_multicomp_spikein_fromBam(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "split_bam",
            "--bamExt",
            "_host.bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--spikeinSizeFactorsFile",
            ifs / "bam_input" / "spikein_size_factors.txt",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 89

    def test_multicomp_spikein_fromBam_genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "split_bam",
            "--bamExt",
            "_host.bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--spikeinSizeFactorsFile",
            ifs / "bam_input" / "spikein_size_factors.txt",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 95

    def test_multicomp_spikein_fromBam_noInput(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "split_bam",
            "--bamExt",
            "_host.bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--spikeinSizeFactorsFile",
            ifs / "bam_input" / "spikein_size_factors.txt",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 60

    def test_multicomp_spikein_fromBam_noInput_genrich(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "split_bam",
            "--bamExt",
            "_host.bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--spikeinSizeFactorsFile",
            ifs / "bam_input" / "spikein_size_factors.txt",
            "--useSpikeInForNorm",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "Genrich",
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 63

    def test_multicomp_fromBam_noInput_SEACR(self, ifs):
        ci = [
            "ChIPseq",
            "-d",
            ifs / "outdir",
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--peakCaller",
            "SEACR",
            ifs / "org.yaml",
            ifs / "chipdict_noControl.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 89


class TestmRNAseq:
    def test_default(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 165

    def test_DE(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 166

    def test_DE_LRT(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--LRT",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 166

    def test_rMats(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--rMats",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 168

    def test_rMats_multicomp(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--rMats",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 173

    def test_almode(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "alignment",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 123

    def test_trim(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 175

    def test_alfreemode(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "alignment-free,deepTools_qc",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 195

    def test_bcExtract(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--bcExtract",
            "--trim",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 166

    def test_bcExtractUMIdedup(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--bcExtract",
            "--trim",
            "--UMIDedup",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 175

    def test_multicomp_alignment(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "alignment",
            "--rMats",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 130

    def test_multicomp_alfree(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "alignment-free",
            "--rMats",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 133

    def test_SE(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 147

    def test_SEalmode(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "alignment",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 105

    def test_SEtrim(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 156

    def test_SEalfreemode(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "alignment-free,deepTools_qc",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 176

    def test_SEfastqc(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--trim",
            "--fastqc",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 174

    def test_SEfrombam(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--fromBAM",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 103

    def test_threeprime(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "three-prime-seq",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 189

    def test_threeprimeqc(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "three-prime-seq,deepTools_qc",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 232

    def test_allelic(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "-m",
            "allelic-mapping,deepTools_qc",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1,strain2",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 262

    def test_allelicfrombam(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "allelic_bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--fromBAM",
            "-m",
            "allelic-mapping,deepTools_qc",
            "--SNPfile",
            ifs / "allelic_input" / "snpfile.txt",
            "--NMaskedIndex",
            ifs / "allelic_input" / "Ngenome",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 197

    def test_allelicDE(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "-m",
            "allelic-mapping,deepTools_qc",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1,strain2",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 263

    def test_allelicDE_SNPfile(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "-m",
            "allelic-mapping,deepTools_qc",
            "--SNPfile",
            ifs / "allelic_input" / "snpfile.txt",
            "--NMaskedIndex",
            ifs / "allelic_input" / "Ngenome",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 261

    def test_allelicDEsinglestrain(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "-m",
            "allelic-mapping,deepTools_qc",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 263

    def test_allelicDEalfree(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1",
            "-m",
            "allelic-mapping,deepTools_qc,alignment-free",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 339

    def test_allelic_count_fromBam_singlecomp(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "allelic_bam_input" / "allelic_bams",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--fromBAM",
            "--bamExt",
            ".sorted.bam",
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "-m",
            "allelic-counting",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 105

    def test_allelic_count_fromBam_multicomp(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "allelic_bam_input" / "allelic_bams",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--fromBAM",
            "--bamExt",
            ".sorted.bam",
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "-m",
            "allelic-counting",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 108

    def test_allelic_mapping_fromBam_multicomp(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "allelic_bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--fromBAM",
            "--bamExt",
            ".filtered.bam",
            "-m",
            "allelic-mapping,deepTools_qc",
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--SNPfile",
            ifs / "allelic_input" / "snpfile.txt",
            "--NMaskedIndex",
            ifs / "allelic_input" / "Ngenome",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 201

    def test_allelic_alfree_multicomp(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "-m",
            "allelic-mapping,deepTools_qc,alignment-free",
            "--VCFfile",
            ifs / "allelic_input" / "file.vcf.gz",
            "--strains",
            "strain1",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 340

    def test_whatshap_allelic(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "-m",
            "allelic-whatshap,deepTools_qc",
            "--phasedVcf",
            ifs / "allelic_input" / "file.vcf.gz",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 208

    def test_whatshap_allelic_fromBAM(self, ifs):
        ci = [
            "mRNAseq",
            "-i",
            ifs / "allelic_bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            "--fromBAM",
            "--bamExt",
            ".filtered.bam",
            ifs / "org.yaml",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "-m",
            "allelic-whatshap,deepTools_qc",
            "--phasedVcf",
            ifs / "allelic_input" / "file.vcf.gz",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 127


class TestncRNAseq:
    def test_default(self, ifs):
        ci = [
            "ncRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 136

    def test_DE(self, ifs):
        ci = [
            "ncRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 138

    def test_SE(self, ifs):
        ci = [
            "ncRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 119

    def test_frombam(self, ifs):
        ci = [
            "ncRNAseq",
            "-i",
            ifs / "bam_input" / "filtered_bam",
            "--fromBAM",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 93

    def test_multicomp(self, ifs):
        ci = [
            "ncRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 141


class TestSmRNAseq:
    def test_default(self, ifs):
        ci = [
            "smRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 148

    def test_SE(self, ifs):
        ci = [
            "smRNAseq",
            "-i",
            ifs / "SE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 120

    def test_DAG(self, ifs):
        ci = [
            "smRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--DAG",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 148


class TestscRNAseq:
    def test_default(self, ifs):
        ci = [
            "scRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--mode",
            "STARsolo",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 149

    def test_skipvelo(self, ifs):
        ci = [
            "scRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--mode",
            "STARsolo",
            "--skipVelocyto",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 149

    def test_alevin(self, ifs):
        ci = [
            "scRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--mode",
            "Alevin",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 78

    def test_alevinskipvelo(self, ifs):
        ci = [
            "scRNAseq",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--mode",
            "Alevin",
            "--skipVelocyto",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 66


class TestWGBS:
    def test_default(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 146

    def test_no_sampleSheet(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 142

    def test_bwameth2(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--aligner",
            "bwameth2",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 146

    def test_trimgcbias(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "outdir",
            "--trim",
            "--GCbias",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 156
        assert "cutadapt" in _p.stdout

    def test_frombam(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--fromBAM",
            "--GCbias",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 84

    def test_frombamfqc(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--fromBAM",
            "--GCbias",
            "--fastqc",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 84

    def test_frombamskipqc(self, ifs):
        ci = [
            "WGBS",
            "-i",
            ifs / "bam_input" / "filtered_bam",
            "-o",
            ifs / "outdir",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--fromBAM",
            "--skipBamQC",
            "--fastqc",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 59


class TestATAC:
    def test_default(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 63

    def test_no_sampleSheet(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 47

    def test_genrich(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--peakCaller",
            "Genrich",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 74

    def test_HMMRATAC(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--peakCaller",
            "HMMRATAC",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 73

    def test_sieve(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--maxFragmentSize",
            "120",
            "--qval",
            "0.1",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 63

    def test_frombam(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 114

    def test_multicomp_default(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 79

    def test_multicomp_genrich(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--peakCaller",
            "Genrich",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 92

    def test_multicomp_HMMRATAC(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--peakCaller",
            "HMMRATAC",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 89

    def test_multicomp_sieve(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--maxFragmentSize",
            "120",
            "--qval",
            "0.1",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 79

    def test_multicomp_frombam(self, ifs):
        ci = [
            "ATACseq",
            "-d",
            ifs / "bam_input",
            "--sampleSheet",
            ifs / "sampleSheet_mc.tsv",
            "--snakemakeOptions",
            SMKOPTS,
            "--fromBAM",
            ifs / "bam_input" / "filtered_bam",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 130


class TestHIC:
    def test_default(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 102

    def test_ice(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--correctionMethod",
            "ICE",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 111

    def test_trim(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--trim",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 111

    def test_dpnii(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--enzyme",
            "DpnII",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 102

    def test_two_enzymes(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--enzyme",
            "MseI",
            "--enzyme",
            "CviQI",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 102

    def test_notad(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--noTAD",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 93

    def test_bwamem2(self, ifs):
        ci = [
            "HiC",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--aligner",
            "bwa-mem2",
            ifs / "org.yaml",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 102


class Testpreprocessing:
    def test_default(self, ifs):
        ci = [
            "preprocessing",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--fastqc",
            "--optDedupDist",
            "2500",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 84

    def test_DAG(self, ifs):
        ci = [
            "preprocessing",
            "-i",
            ifs / "PE",
            "-o",
            ifs / "output",
            "--snakemakeOptions",
            SMKOPTS,
            "--fastqc",
            "--optDedupDist",
            "2500",
            "--DAG",
        ]
        print(" ".join([str(i) for i in ci]))
        _p = sp.run(ci, capture_output=True, text=True)
        assert _p.returncode == 0
        assert parseSpOut(_p) == 84
