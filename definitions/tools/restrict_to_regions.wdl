version 1.0

# Keeps whole read templates (selected by read name) that have any record in
# regions_bed, plus every unmapped read and its mate.
# Input must be grouped by read name, as sequenceAlignAndTag writes it; -N
# preserves that order. See docs/wgs_mode.md.
task restrictToRegions {
  input {
    File bam
    File regions_bed
  }

  Int cores = 4
  Int space_needed_gb = 10 + round(size(bam, "GB")*1.5)
  runtime {
    preemptible: 1
    maxRetries: 2
    memory: "16GB"
    cpu: cores
    docker: "mgibio/samtools-cwl:1.16.1"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outname = "restricted.bam"
  command <<<
    set -euo pipefail
    export LC_ALL=C  # byte-order sort, so -u never merges distinct names

    /opt/samtools/bin/samtools view -@ ~{cores} -L "~{regions_bed}" "~{bam}" | cut -f 1 > names.txt
    # The HLA typers read all unmapped reads.
    /opt/samtools/bin/samtools view -@ ~{cores} -f 4 -F 0x900 "~{bam}" | cut -f 1 >> names.txt
    sort -u -S 8G names.txt -o names.txt
    [[ -s names.txt ]] || { echo "no reads overlap the regions" >&2; exit 1; }
    echo "restrictToRegions: keeping $(wc -l < names.txt) templates" >&2

    /opt/samtools/bin/samtools view -@ ~{cores} -b -N names.txt -o "~{outname}" "~{bam}"
  >>>

  output {
    File restricted_bam = outname
  }
}

workflow wf {
  input {
    File bam
    File regions_bed
  }
  call restrictToRegions {
    input:
    bam=bam,
    regions_bed=regions_bed
  }
}
