version 1.0

import "../types.wdl"  # !UnusedImport

task sequenceAlignAndTag {
  input {
    SequenceData unaligned
    TrimmingOptions? trimming
    File reference
    File reference_alt
    File reference_amb
    File reference_ann
    File reference_bwt
    File reference_pac
    File reference_0123
    # WGS mode: keep only read templates with a record in these regions or an
    # unmapped read (merged BED from tools/wgs_regions_bed.wdl)
    File? restrict_to_bed
  }

  # Disk space
  Float data_size = size([unaligned.sequence.bam, unaligned.sequence.fastq1, unaligned.sequence.fastq2], "GB")
  Float reference_size = size([reference, reference_alt, reference_amb, reference_ann, reference_bwt, reference_pac, reference_0123], "GB")
  Int space_needed_gb = 10 + ceil(5*data_size + reference_size)
  # CPU |  Memory / RAM
  #24 bwa cores + 1 for samblaster + 2 for samtools view
  Int cores = 27 
  # mem values tested on a 60x WGS bam with up to 30 cores. Lower values would 
  # be fine for exome if we ever want to optimize to that extent
  # Mem does not seem to be as dependent on # of cores as I expected
  Int instance_memory_gb = 76 
  Int jvm_memory_gb = 4
  runtime {
    preemptible: 1
    maxRetries: 2
    docker: "mgibio/alignment_helper-cwl:2.2.1"
    memory: "~{instance_memory_gb}GB"
    cpu: cores
    bootDiskSizeGb: space_needed_gb
    disks: "local-disk ~{space_needed_gb} HDD"
  }

  String outname = "refAligned.bam"
  command <<<
    set -o pipefail
    set -o errexit
    set -o nounset

    # destructure unaligned
    MODE=~{if defined(unaligned.sequence.bam) then "bam" else "fastq" }
    BAM="~{unaligned.sequence.bam}"
    FASTQ1="~{unaligned.sequence.fastq1}"
    FASTQ2="~{unaligned.sequence.fastq2}"
    REFERENCE="~{reference}"
    READGROUP="~{unaligned.readgroup}"
    # destructure trimming
    RUN_TRIMMING=~{if defined(trimming) then "true" else "false"}
    TRIMMING_ADAPTERS=~{if defined(trimming) then "~{select_first([trimming]).adapters}" else ""}
    TRIMMING_ADAPTER_MIN_OVERLAP=~{if defined(trimming) then "~{select_first([trimming]).min_overlap}" else ""}
    RESTRICT_TO_BED="~{if defined(restrict_to_bed) then restrict_to_bed else ""}"

    cat > keep_templates_in_regions.pl <<'PERL'
    use strict;
    use warnings;

    # Keeps whole read templates that touch the regions in a BED file.
    # Reads SAM on stdin, grouped by read name as bwa-mem2 | samblaster writes it,
    # and writes SAM to stdout. A template (all records sharing a read name) is
    # kept if any of its records is unmapped or overlaps a region. Header lines
    # pass through. The BED must be sorted and merged per contig.

    my $UNMAPPED = 0x4;
    my (%region_starts, %region_ends);

    sub load_regions {
        my ($bed_path) = @_;
        open(my $bed, '<', $bed_path) or die "cannot open $bed_path: $!";
        while (my $line = <$bed>) {
            chomp $line;
            my ($contig, $start, $end) = split(/\t/, $line);
            push @{ $region_starts{$contig} }, $start;
            push @{ $region_ends{$contig} }, $end;
        }
        close($bed);
    }

    # Reference bases covered by a CIGAR: the M, D, N, = and X operations.
    sub reference_length {
        my ($cigar) = @_;
        my $length = 0;
        while ($cigar =~ /(\d+)([MDN=X])/g) {
            $length += $1;
        }
        return $length;
    }

    # Index of the last region that starts before $position, or -1 if none does.
    sub last_region_starting_before {
        my ($starts, $position) = @_;
        my ($low, $high) = (0, scalar(@$starts));
        while ($low < $high) {
            my $middle = int(($low + $high) / 2);
            if ($starts->[$middle] < $position) {
                $low = $middle + 1;
            } else {
                $high = $middle;
            }
        }
        return $low - 1;
    }

    sub touches_regions {
        my ($flag, $contig, $position, $cigar) = @_;
        return 1 if $flag & $UNMAPPED;
        my $starts = $region_starts{$contig};
        return 0 unless defined $starts;
        my $alignment_start = $position - 1;    # SAM is 1-based, BED 0-based
        my $alignment_end = $alignment_start + reference_length($cigar);
        # Regions do not overlap, so only the last one starting before the
        # alignment ends can overlap it.
        my $i = last_region_starting_before($starts, $alignment_end);
        return $i >= 0 && $region_ends{$contig}[$i] > $alignment_start;
    }

    load_regions($ARGV[0]);

    my @template;
    my $template_name = '';
    my $keep = 0;
    while (my $line = <STDIN>) {
        if (substr($line, 0, 1) eq '@') {
            print $line;
            next;
        }
        my ($name, $flag, $contig, $position, $mapq, $cigar) = split(/\t/, $line, 7);
        if ($name ne $template_name) {
            print @template if $keep;
            @template = ();
            $template_name = $name;
            $keep = 0;
        }
        push @template, $line;
        $keep ||= touches_regions($flag, $contig, $position, $cigar);
    }
    print @template if $keep;
    PERL

    # Passes SAM through unchanged unless restrict_to_bed is set.
    function keep_templates () {
        if [[ -n "$RESTRICT_TO_BED" ]]; then
            /usr/bin/perl keep_templates_in_regions.pl "$RESTRICT_TO_BED"
        else
            cat
        fi
    }

    function bwa_blast_view () {
        /usr/local/bin/bwa-mem2 mem -K 100000000 -t ~{cores-3} -Y -p -R "$READGROUP" "$REFERENCE" /dev/stdin \
            | /usr/local/bin/samblaster -a --addMateTags \
            | keep_templates \
            | /opt/samtools/bin/samtools view -@ 2 -b -S /dev/stdin
    }

    if [[ "$MODE" == "fastq" ]]; then
        if [[ "$RUN_TRIMMING" == "false" ]]; then
            /usr/local/bin/bwa-mem2 mem -K 100000000 -t ~{cores-3} -Y -R "$READGROUP" "$REFERENCE" $FASTQ1 $FASTQ2 \
                | /usr/local/bin/samblaster -a --addMateTags \
                | keep_templates \
                | /opt/samtools/bin/samtools view -@ 2 -b -S /dev/stdin > "~{outname}"
        else
            /opt/flexbar/flexbar --adapters "$TRIMMING_ADAPTERS" --reads $FASTQ2 --reads2 $FASTQ2 --adapter-trim-end LTAIL --adapter-min-overlap "$TRIMMING_ADAPTER_MIN_OVERLAP" --adapter-error-rate 0.1 --max-uncalled 300 --stdout-reads \
                | bwa_blast_view > "~{outname}"
        fi
    fi
    if [[ "$MODE" == "bam" ]]; then
        if [[ "$RUN_TRIMMING" == "false" ]]; then
            /usr/bin/java -Xmx~{jvm_memory_gb}g -jar /opt/picard/picard.jar SamToFastq I=$BAM INTERLEAVE=true INCLUDE_NON_PF_READS=true FASTQ=/dev/stdout \
                | bwa_blast_view > "~{outname}"
        else
            /usr/bin/java -Xmx~{jvm_memory_gb}g -jar /opt/picard/picard.jar SamToFastq I=$BAM INTERLEAVE=true INCLUDE_NON_PF_READS=true FASTQ=/dev/stdout \
                | /opt/flexbar/flexbar --adapters "$TRIMMING_ADAPTERS" --reads - --interleaved --adapter-trim-end LTAIL --adapter-min-overlap "$TRIMMING_ADAPTER_MIN_OVERLAP" --adapter-error-rate 0.1 --max-uncalled 300 --stdout-reads \
                | bwa_blast_view > "~{outname}"
        fi
    fi
  >>>

  output {
    File aligned_bam = outname
  }
}

workflow wf {
  input {
    SequenceData unaligned
    TrimmingOptions? trimming
    File reference
    File reference_alt
    File reference_amb
    File reference_ann
    File reference_bwt
    File reference_pac
    File reference_0123
    File? restrict_to_bed
  }
  call sequenceAlignAndTag {
    input:
    unaligned=unaligned,
    trimming=trimming,
    reference=reference,
    reference_alt=reference_alt,
    reference_amb=reference_amb,
    reference_ann=reference_ann,
    reference_bwt=reference_bwt,
    reference_pac=reference_pac,
    reference_0123=reference_0123,
    restrict_to_bed=restrict_to_bed
  }
}
