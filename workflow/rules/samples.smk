rule prepare_samples:
    input:
        manifest="config/samples.tsv"
    output:
        validado="results/samples/manifest.validado"
    log:
        "logs/prepare_samples/prepare_samples.log"
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    shell:
        "python scripts/validate_manifest.py {input.manifest} > {log} 2>&1 && touch {output.validado}"
