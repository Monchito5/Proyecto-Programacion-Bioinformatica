rule prepare_samples:
    input:
        manifest=MANIFEST,
    output:
        validado="results/samples/manifest.validado",
    log:
        "logs/prepare_samples/prepare_samples.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    shell:
        "python -m scripts.validate_manifest {input.manifest} > {log} 2>&1 && touch {output.validado}"
