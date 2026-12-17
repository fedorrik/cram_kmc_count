version 1.0

workflow cram_kmc_count_wf {
    call cram_kmc_count

    output {
        File cram_kmc_common_txt = cram_kmc_count.cram_kmc_common_txt_out
    }

    meta {
        description: "Count canonical target k-mers in CRAM reads using SAMtools and KMC."
    }
}

task cram_kmc_count {
    input {
        File input_cram
        File reference_fasta
        File? reference_fai
        Array[String] kmers
        String sample_name

        Int kmer_len = 18
        Int min_cutoff = 0
        Int max_count = 10000000
        Int thread_count = 12
        Int mem_size_gb = 36
        Int addl_disk = 384
        Int preempts = 2
    }

    Int input_size = ceil(size(input_cram, "GB"))
    Int reference_size = ceil(size(reference_fasta, "GB"))
    Int final_disk_size = input_size * 10 + reference_size + addl_disk
    Int sam_threads = if thread_count > 1 then thread_count - 1 else 0

    command <<<
        set -eux -o pipefail
        TIMEFORMAT='TIMING wall=%3Rs user=%3Us sys=%3Ss cpu=%P'

        log_resources() {
            printf 'RESOURCE %s ' "$(date -u +%FT%TZ)"
            df -Pk . | awk 'NR == 2 {
                printf "disk_used_KiB=%s disk_free_KiB=%s", $3, $4
            }'
            if [ -r /sys/fs/cgroup/memory.current ]; then
                printf ' mem_current_bytes=%s' "$(cat /sys/fs/cgroup/memory.current)"
            fi
            if [ -r /sys/fs/cgroup/memory.peak ]; then
                printf ' mem_peak_bytes=%s' "$(cat /sys/fs/cgroup/memory.peak)"
            elif [ -r /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then
                printf ' mem_peak_bytes=%s' "$(cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes)"
            fi
            if [ -r /sys/fs/cgroup/memory.stat ]; then
                awk '$1 == "anon" {printf " mem_anon_bytes=%s", $2}' /sys/fs/cgroup/memory.stat
            fi
            printf '\n'
        }

        (
            set +x
            while true; do
                log_resources
                sleep 5
            done
        ) >&2 &
        monitor_pid=$!

        cleanup() {
            local rc=$?
            set +x
            kill "$monitor_pid" 2>/dev/null || true
            wait "$monitor_pid" 2>/dev/null || true
            log_resources >&2 || true
            exit "$rc"
        }
        trap cleanup EXIT

        date +"%D %T"
        echo "Preparing reference"
        ln -s "~{reference_fasta}" reference.fa
        if [ -n "~{default="" reference_fai}" ]; then
            ln -s "~{default="" reference_fai}" reference.fa.fai
        else
            time samtools faidx reference.fa
        fi

        date +"%D %T"
        echo "Converting CRAM to FASTA"
        time samtools fasta \
            -@ ~{sam_threads} \
            -F 0x900 \
            --reference reference.fa \
            "~{input_cram}" \
            > reads.fa
        du -h reads.fa
        log_resources >&2

        date +"%D %T"
        echo "Creating reads kmer DB"
        mkdir kmc_tmp_dir
        time kmc \
            -fa \
            -t~{thread_count} \
            -k~{kmer_len} \
            -m~{mem_size_gb} \
            -ci~{min_cutoff} \
            -cs~{max_count} \
            reads.fa \
            "~{sample_name}" \
            kmc_tmp_dir/
        log_resources >&2
        rm reads.fa

        date +"%D %T"
        echo "Creating query kmer DB"
        awk '{print ">" NR; print toupper($0)}' \
            "~{write_lines(kmers)}" > query_kmers.fa
        time kmc \
            -fa \
            -k~{kmer_len} \
            -ci0 \
            -t~{thread_count} \
            -m~{mem_size_gb} \
            query_kmers.fa \
            query_kmers \
            kmc_tmp_dir/

        date +"%D %T"
        echo "Intersecting kmer DBs"
        time kmc_tools \
            -t~{thread_count} \
            simple \
            "~{sample_name}" \
            query_kmers \
            intersect \
            common-kmers \
            -ocleft

        date +"%D %T"
        echo "Dumping results"
        time kmc_tools \
            -t~{thread_count} \
            transform \
            common-kmers \
            dump \
            "~{sample_name}.txt"
        cat "~{sample_name}.txt"
        date +"%D %T"
        echo "Finished"
    >>>

    output {
        File cram_kmc_common_txt_out = "~{sample_name}.txt"
    }

    runtime {
        memory: mem_size_gb + " GB"
        cpu: thread_count
        disks: "local-disk " + final_disk_size + " SSD"
        docker: "staphb/shovill:1.4.2"
        preemptible: preempts
    }
}
