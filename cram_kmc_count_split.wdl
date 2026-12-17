version 1.0

workflow cram_kmc_count_split_wf {
    call cram_to_fasta

    call cram_kmc_count {
        input:
            input_fasta = cram_to_fasta.reads_fasta
    }

    output {
        File cram_kmc_common_txt = cram_kmc_count.cram_kmc_common_txt_out
    }

    meta {
        description: "Convert CRAM reads to FASTA and count canonical target k-mers with KMC in separate tasks."
    }
}

task cram_to_fasta {
    input {
        File input_cram
        File reference_fasta
        File? reference_fai

        Int thread_count = 4
        Int mem_size_gb  = 8
        Int disk_size_gb = 200
        Int preempts     = 2
    }

    Int sam_threads = if thread_count > 1 then thread_count - 1 else 0

    command <<<
        set -eux -o pipefail
        TIMEFORMAT='TIMING wall=%3Rs user=%3Us sys=%3Ss cpu=%P'

        date +"%D %T"
        echo "Preparing reference"

        ln -s "~{reference_fasta}" reference.fa

        if [ -n "~{default="" reference_fai}" ]; then
            ln -s "~{default="" reference_fai}" reference.fa.fai
        else
            time samtools faidx reference.fa
        fi

        df -h .

        date +"%D %T"
        echo "Converting CRAM to FASTA"

        time samtools fasta \
            -@ ~{sam_threads} \
            -F 0x900 \
            --reference reference.fa \
            "~{input_cram}" \
            > reads.fa

        du -h reads.fa
        df -h .

        if [ -r /sys/fs/cgroup/memory.peak ]; then
            printf 'RESOURCE mem_peak_bytes=%s\n' \
                "$(cat /sys/fs/cgroup/memory.peak)" >&2
        fi

        date +"%D %T"
        echo "Finished CRAM conversion"
    >>>

    output {
        File reads_fasta = "reads.fa"
    }

    runtime {
        cpu: thread_count
        memory: mem_size_gb + " GB"
        disks: "local-disk " + disk_size_gb + " SSD"
        docker: "staphb/shovill:1.4.2"
        preemptible: preempts
    }
}

task cram_kmc_count {
    input {
        File input_fasta
        Array[String] kmers
        String sample_name

        Int kmer_len    = 18
        Int min_cutoff  = 0
        Int max_count   = 10000000

        Int thread_count = 12
        Int mem_size_gb  = 36
        Int disk_size_gb = 364
        Int preempts     = 2
    }

    command <<<
        set -eux -o pipefail
        TIMEFORMAT='TIMING wall=%3Rs user=%3Us sys=%3Ss cpu=%P'

        log_resources() {
            printf 'RESOURCE %s ' "$(date -u +%FT%TZ)"
            df -Pk . | awk 'NR == 2 {
                printf "disk_used_KiB=%s disk_free_KiB=%s", $3, $4
            }'

            if [ -r /sys/fs/cgroup/memory.peak ]; then
                printf ' mem_peak_bytes=%s' \
                    "$(cat /sys/fs/cgroup/memory.peak)"
            fi

            if [ -r /sys/fs/cgroup/memory.stat ]; then
                awk '$1 == "anon" {printf " mem_anon_bytes=%s", $2}' \
                    /sys/fs/cgroup/memory.stat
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
        echo "Creating reads kmer DB"

        mkdir kmc_tmp_dir

        time kmc \
            -fa \
            -t~{thread_count} \
            -k~{kmer_len} \
            -m~{mem_size_gb} \
            -ci~{min_cutoff} \
            -cs~{max_count} \
            "~{input_fasta}" \
            reads_db \
            kmc_tmp_dir/

        log_resources >&2

        date +"%D %T"
        echo "Creating query kmer DB"

        awk '{print ">" NR; print toupper($0)}' \
            "~{write_lines(kmers)}" > query_kmers.fa

        time kmc \
            -fa \
            -t~{thread_count} \
            -k~{kmer_len} \
            -m~{mem_size_gb} \
            -ci0 \
            query_kmers.fa \
            query_kmers \
            kmc_tmp_dir/

        date +"%D %T"
        echo "Intersecting kmer DBs"

        time kmc_tools \
            -t~{thread_count} \
            simple \
            reads_db \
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
        echo "Finished KMC counting"
    >>>

    output {
        File cram_kmc_common_txt_out = "~{sample_name}.txt"
    }

    runtime {
        cpu: thread_count
        memory: mem_size_gb + " GB"
        disks: "local-disk " + disk_size_gb + " SSD"
        docker: "staphb/shovill:1.4.2"
        preemptible: preempts
    }
}
