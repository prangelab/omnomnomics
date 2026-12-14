# Salmon transcript quantification

## Omnomnomics Snake Rule ##
import tempfile
from pathlib import Path


rule quantify_salmon:
    wildcard_constraints:
        sample="|".join(re.escape(sample) for sample in salmon_plan["samples"])
    input:
        spec=lambda wc: salmon_plan["sample_specs"][wc.sample],
        reference=salmon_plan["reference_file"],
        r1=lambda wc: [preparation_trimmed_input(lane["unit"], 1) for lane in salmon_plan["reads"][wc.sample]],
        r2=lambda wc: [preparation_trimmed_input(lane["unit"], 2) for lane in salmon_plan["reads"][wc.sample]]
        if salmon_plan["paired"] else [],
    output:
        directory(os.path.join(salmon_root, "{sample}"))
    threads:
        Threads_Per_Rule["3"]
    resources:
        mem_mb=Memory_Per_Rule["3"],
        partition=master_config["partition"],
        runtime=Runtime_Per_Rule["3"],
        worker_constraint=master_config.get("worker_constraint") or "NA",
    run:
        step, sample, rule_name = 3, wildcards.sample, "quantify_salmon"
        tracking = begin_step_sample(step, sample, rule_name)
        try:
            dest = Path(output[0])
            dest.parent.mkdir(parents=True, exist_ok=True)
            log_it(logfile, salmon_plan["salmon_version"], "SALMON VERSION")
            with tempfile.TemporaryDirectory(prefix=f".{sample}.", dir=dest.parent) as stage, \
                    tempfile.TemporaryDirectory(prefix="salmon-rad-") as scratch:
                publish = Path(stage) / "quant"
                command = [salmon_plan["salmon"], "quant", "-i", salmon_plan["index"],
                           "-l", salmon_plan["libtype"], "-p", str(threads), "-o", str(publish),
                           "--radScratchDir", scratch]
                if input.r2:
                    command.extend(["-1", *input.r1, "-2", *input.r2])
                else:
                    command.extend(["-r", *input.r1])
                    if salmon_plan["frag_mean"] is not None:
                        command.extend(["--fldMean", str(salmon_plan["frag_mean"]),
                                        "--fldSD", str(salmon_plan["frag_sd"])])
                if shutil.disk_usage(scratch).free < sum(os.path.getsize(path) for path in [*input.r1, *input.r2]):
                    log_it(logfile, f"{sample}: free scratch is smaller than the FASTQ input.", "SALMON SCRATCH")
                record_step_command(step, sample, shlex.join(command))
                subprocess.run(command, check=True)
                stats = rna_quant.check_quant(publish, set(rna_quant.read_mapping(salmon_plan["mapping"])), sample)
                if salmon_plan["libtype"] == "A" and not stats.get("detected_library_type"):
                    log_it(logfile, f"{sample}: Salmon did not report a detected library type. Verify the protocol "
                           "and consider setting --salmon-library-type explicitly.", "SALMON LIBRARY TYPE")
                spec = rna_quant.read_json(input.spec)
                rna_quant.write_json(publish / "quant.json", {
                    **spec, "command": command, "quant_sha256": rna_quant.sha256(publish / "quant.sf"),
                })
                publish.rename(dest)
            finish_step_sample(step, sample, rule_name, tracking["start_time"], "OK")
        except Exception:
            finish_step_sample(step, sample, rule_name, tracking["start_time"], "FAIL")
            raise
