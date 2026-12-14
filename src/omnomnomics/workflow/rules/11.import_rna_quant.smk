# Transcript-to-gene aggregation

## Omnomnomics Snake Rule ##
import tempfile
from pathlib import Path


rule import_rna_quant:
    input:
        quant=[os.path.join(salmon_root, sample) for sample in salmon_plan["samples"]],
        spec=salmon_plan["import_spec"],
        mapping=salmon_plan["mapping"],
        script=os.path.join(workflow_root, "R", "rna_tximport.R"),
    output:
        directory(rna_import_dir)
    threads:
        Threads_Per_Rule["11"]
    resources:
        mem_mb=Memory_Per_Rule["11"],
        partition=master_config["partition"],
        runtime=Runtime_Per_Rule["11"],
        worker_constraint=master_config.get("worker_constraint") or "NA",
    run:
        step, sample, rule_name = 11, "aggregate", "import_rna_quant"
        tracking = begin_step_sample(step, sample, rule_name)
        try:
            dest = Path(output[0])
            dest.parent.mkdir(parents=True, exist_ok=True)
            targets = set(rna_quant.read_mapping(input.mapping))
            samples = salmon_plan["samples"]
            with tempfile.TemporaryDirectory(prefix=".rna-import.", dir=dest.parent) as stage:
                publish = Path(stage) / "import"
                publish.mkdir()
                files, quant_hashes = [], {}
                metrics = ("num_processed", "num_mapped", "percent_mapped", "num_decoy_fragments",
                           "detected_library_type", "frag_length_mean", "frag_length_sd")
                with (publish / "salmon_sample_qc.tsv").open("w") as qc:
                    writer = csv.writer(qc, delimiter="\t", lineterminator="\n")
                    writer.writerow(["sample_id", *metrics])
                    for name, folder in zip(samples, input.quant, strict=True):
                        stats = rna_quant.check_quant(folder, targets, name, salmon_plan["index_id"])
                        writer.writerow([name, *(stats.get(key) for key in metrics)])
                        path = Path(folder) / "quant.sf"
                        files.append(str(path))
                        quant_hashes[name] = rna_quant.sha256(path)
                command = [salmon_plan["rscript"], "--vanilla", input.script, input.mapping, str(publish),
                           *files]
                log_it(logfile, salmon_plan["tximport_version"], "TXIMPORT VERSION")
                record_step_command(step, sample, shlex.join(command))
                subprocess.run(command, check=True)
                shutil.copyfile(input.mapping, publish / "tx2gene.tsv")
                shutil.copyfile(salmon_plan["reference_file"], publish / "reference.json")
                manifest = rna_quant.read_json(input.spec)
                rna_quant.write_json(publish / "import.json", {
                    **manifest, "assembly": config["THEGENOME"], "countsFromAbundance": "no",
                    "quant_sha256": quant_hashes,
                    "files": {path.name: rna_quant.sha256(path) for path in sorted(publish.iterdir())},
                })
                publish.rename(dest)
            finish_step_sample(step, sample, rule_name, tracking["start_time"], "OK")
        except Exception:
            finish_step_sample(step, sample, rule_name, tracking["start_time"], "FAIL")
            raise
