// Shared Groovy helper functions for nf-metabarcoding.
//
// Extracted verbatim from main.nf so they can be `include`d by the
// entry workflow and (as the per-part split proceeds) by the process
// modules that reference normalize_path() in their publishDir / storeDir
// directives. No behaviour change — pure code movement.

def normalize_path(value) {
    // [S60]: expand a leading shell-style `~` in a path string. Nextflow's
    // `file()` does not perform tilde expansion (that is a shell
    // construct), so a quoted '~/...' on the CLI or a '~/...' read from
    // a -params-file would otherwise be joined to launchDir and yield a
    // dangling work-dir symlink. Handles four shapes:
    //   - null         -> null   (preserve "unset")
    //   - List         -> recurse element-wise
    //   - String       -> expand if it starts with `~` (or `~/`, `~user/`);
    //                     comma-separated strings are split, expanded
    //                     per-segment, and re-joined so the downstream
    //                     `split(',')` callers keep working.
    //   - other        -> coerce to String and apply the rules above
    if ( value == null ) {
        return null
    }
    if ( value instanceof List ) {
        return value.collect { normalize_path(it) }
    }
    def s = value.toString()
    if ( s.contains(',') ) {
        return s.split(',')
            .collect { it.trim() }
            .findAll { it }
            .collect { normalize_path(it) }
            .join(',')
    }
    if ( s == '~' ) {
        return System.getProperty('user.home')
    }
    if ( s.startsWith('~/') ) {
        return System.getProperty('user.home') + s.substring(1)
    }
    if ( s.startsWith('~') ) {
        // `~user` or `~user/<rest>` — best-effort lookup.
        def slash = s.indexOf('/')
        def user
        def rest
        if ( slash < 0 ) {
            user = s.substring(1)
            rest = ''
        } else {
            user = s.substring(1, slash)
            rest = s.substring(slash)
        }
        def home = lookup_user_home(user)
        if ( home ) {
            return home + rest
        }
        // unknown user — pass through unchanged
    }
    return s
}


def lookup_user_home(String user) {
    // [S60] helper: resolve `~user` by trying `getent passwd <user>`
    // first, then falling back to a /etc/passwd scan. Returns null
    // when the user can't be found.
    // tokenize(':') drops empty fields, which shifts the home-dir
    // index when the GECOS column is blank (a common configuration).
    // split(':', -1) preserves every column, so fields[5] is always the
    // home directory per the passwd(5) layout.
    try {
        def proc = ['getent', 'passwd', user].execute()
        proc.waitFor()
        if ( proc.exitValue() == 0 ) {
            def fields = proc.text.trim().split(':', -1)
            if ( fields.size() >= 6 ) {
                return fields[5]
            }
        }
    } catch (Exception ignored) {
        // getent unavailable (e.g. non-Linux host) — fall through.
    }
    def passwd = new File('/etc/passwd')
    if ( passwd.canRead() ) {
        def match = passwd.readLines()
            .collect { it.split(':', -1) }
            .find { it.size() >= 6 && it[0] == user }
        if ( match ) {
            return match[5]
        }
    }
    return null
}


def coerce_bool(value) {
    // [S06]: normalise a boolean parameter to a real Boolean. A value set in
    // nextflow.config / -params-file arrives as a Groovy Boolean, but the
    // same flag overridden on the command line (`--flag false`) arrives as
    // the String 'false' — which is truthy, so a bare `params.flag ? ..` or
    // `if (params.flag)` test would read `--flag false` as ON. Comparing the
    // string form makes the CLI and the config file behave identically; null
    // (an unset flag) is false. This is the boolean counterpart of the
    // "wrap-at-use-site" pattern already used for path params ([S60]), since
    // Nextflow's params map is read-only from inside a workflow body.
    return "${value}" == 'true'
}


def trimming_switch(no_trimming, skip_trimming) {
    // [S139] (D26): --skip_trimming replaces --no_trimming, which stays
    // valid as a deprecated alias. Both default to null, so "given" and
    // "given as false" can be told apart. Returns [skip:, flag:, error:]:
    // whether trimming is skipped (either flag true), the flag to name
    // in error messages (the one the user set; --skip_trimming when both
    // or neither are given), and an error when both flags are given with
    // different values. Pure (no params access) so it is unit-testable.
    def no_given = ( no_trimming != null )
    def skip_given = ( skip_trimming != null )
    def no_value
    no_value = coerce_bool(no_trimming)
    def skip_value
    skip_value = coerce_bool(skip_trimming)
    def error = null
    if ( no_given && skip_given && no_value != skip_value ) {
        error = ("--no_trimming ${no_trimming} and --skip_trimming ${skip_trimming} " +
            "disagree; --no_trimming is deprecated, use --skip_trimming only").toString()
    }
    def flag = ( no_given && !skip_given ) ? '--no_trimming' : '--skip_trimming'
    return [skip: no_value || skip_value, flag: flag, error: error]
}


def skip_mumu_error(skip_mumu, similar) {
    // [S138] (D26): the three find_similar_sequences knobs ([S42]) only
    // build mumu's match list. With --skip_mumu they have no effect, so a
    // non-default value is rejected rather than silently ignored (the
    // [S102] rule). Returns null or the error message naming --skip_mumu
    // and the changed knobs. Values are compared as numbers (0.840 ==
    // 0.84). The defaults mirror nextflow.config's params block.
    if ( !coerce_bool(skip_mumu) ) {
        return null
    }
    def defaults = [similar_id: '0.84', similar_query_cov: '0.9', similar_maxhits: '10']
    def changed
    changed = defaults
        .findAll { name, value -> new BigDecimal(similar[name].toString()) != new BigDecimal(value) }
        .collect { name, _value -> "--${name} ${similar[name]}" }
    if ( !changed ) {
        return null
    }
    return ("--skip_mumu skips mumu and its similarity search, so " +
        "${changed.join(', ')} would have no effect: leave " +
        "${changed.size() == 1 ? 'it' : 'them'} at the default, or drop " +
        "--skip_mumu").toString()
}


def samples_in_basename(basename) {
    // [S22] (D30): the run's sample count, empty samples included
    // ([S09]), read back from Part B's basename <project>_<N>_samples,
    // with a _notmerged suffix on the shadow path ([S25]). The cleaver
    // takes it as the denominator of its --percentage threshold.
    def parts = basename.toString().tokenize('_')
    return parts[parts.lastIndexOf('samples') - 1] as int
}


def few_samples_warning(n_samples, skip_mumu) {
    // [S140] (D27): with fewer than 3 samples, mumu's co-occurrence test
    // ([S43]) is met trivially, so similar OTUs get merged. Suggest
    // --skip_mumu, unless it is already set. Returns null or one console
    // line of at most 73 characters ([S134]). Pure (no params access)
    // so it is unit-testable; part_B passes the sample count.
    if ( coerce_bool(skip_mumu) || n_samples >= 3 ) {
        return null
    }
    def noun = ( n_samples == 1 ) ? 'sample' : 'samples'
    return "only ${n_samples} ${noun}: mumu may merge distinct OTUs, see --skip_mumu".toString()
}


def effective_outdir(outdir, results_folder) {
    // [S71]: resolve the output root. Precedence: --outdir, then the
    // deprecated --results_folder alias, then the default 'results'.
    // Pure (no params access) so it is unit-testable; resolve_outdir()
    // is the params-reading wrapper. A leading `~` is expanded ([S60]).
    if ( outdir ) {
        return normalize_path(outdir)
    }
    if ( results_folder ) {
        return normalize_path(results_folder)
    }
    return 'results'
}


def resolve_outdir() {
    // [S71]: params-reading wrapper over effective_outdir(). Silent —
    // the --results_folder deprecation warning is emitted once at
    // startup by validate_params(), not here (this runs per publishDir
    // evaluation).
    return effective_outdir(params.outdir, params.results_folder)
}


def publish_dir(part) {
    // [S71]: publishDir target for a given output subdirectory
    // ('per_sample' / 'occurrence_table' / 'pipeline_info').
    return "${resolve_outdir()}/${part}"
}


def pooling_summary(counts) {
    // [S129]: one line for all pooled samples (sample -> file count),
    // logged once so the interactive progress display is not flooded.
    // No path in the line: a line wider than the terminal wraps, and
    // the wrapped part garbles the progress display.
    if ( counts.size() == 1 ) {
        def entry = counts.entrySet().first()
        return "pooling ${entry.value} fastq files into sample ${entry.key}"
    }
    def low = counts.values().min()
    def high = counts.values().max()
    def range = ( low == high ) ? "${low}" : "${low} to ${high}"
    return "pooling fastq files into ${counts.size()} samples (${range} files per sample)"
}

def log_dir(part) {
    // [S71]/D16: publishDir target for step logs, grouped under a
    // dedicated logs/ tree organised by the producing pipeline stage
    // ('part_a/per_sample' / 'part_a' / 'part_b' / 'part_c' — D16
    // superseded D15's data-mirroring layout). Data files keep
    // publish_dir(); logs go here so the two never interleave.
    return "${resolve_outdir()}/logs/${part}"
}


def hash_relabel_flag() {
    // [S65]: the vsearch relabel flag matching params.hash_function,
    // threaded into filter_and_convert_to_fasta as an explicit input.
    // params.hash_function is validated at startup, so only the two
    // expected values reach here.
    return ( params.hash_function == 'md5' ) ? '--relabel_md5' : '--relabel_sha1'
}


def hash_id_length() {
    // [S65]: hex-string width of a params.hash_function digest — SHA1
    // is 40 chars, MD5 is 32 — threaded into the .qual dedup steps as
    // an explicit input so they feed `uniq --check-chars` the right
    // width without assuming a fixed hash length. (Helper functions are
    // not visible inside process shell blocks, hence the input route.)
    return ( params.hash_function == 'md5' ) ? 32 : 40
}


def samplesheet_profile() {
    // [S70]: infer the --input samplesheet profile ('fastq' → Part A,
    // 'fasta' → Part B) from its header columns so the entry-point
    // dispatch can route. Reads only the header line of the
    // user-supplied --input file (a declared input, not a folder scan
    // or an optional-sibling probe), so the parse-time read is
    // deliberate and minimal. Returns null when --input is unset.
    if ( !params.input ) {
        return null
    }
    def header
    header = file(normalize_path(params.input)).withReader { reader ->
        read_bounded_line(reader)
    }
    def cols
    cols = header ? header.split(',').collect { it.trim() } : []
    if ( 'fastq_1' in cols ) {
        return 'fastq'
    }
    if ( 'fasta' in cols ) {
        return 'fasta'
    }
    throw new IllegalArgumentException(
        "--input samplesheet header must contain a 'fastq_1' (fastq " +
        "profile) or 'fasta' (fasta profile) column; got ${cols}"
    )
}


def check_primer_format(String name, value) {
    // [S74]: validate a primer is an IUPAC nucleotide string — the codes
    // A C G T U R Y S W K M B D H V N plus I (inosine), upper- or
    // lower-case, at least 3 nt — the same alphabet reverse_complement.sh
    // understands. Returns the value when valid; throws
    // IllegalArgumentException naming the parameter on a malformed value,
    // so a typo aborts at startup rather than as a confusing cutadapt
    // error mid-run.
    if ( !(value ==~ /(?i)^[ACGTURYSWKMBDHVNI]{3,}$/) ) {
        throw new IllegalArgumentException(
            "--${name} must be an IUPAC nucleotide string (A C G T U plus " +
            "the ambiguity codes R Y S W K M B D H V N and I), at least 3 " +
            "characters, got '${value}'")
    }
    return value
}


def check_accession_format(value) {
    // [S98]: --accession accepts only bioproject and study accessions:
    //   bioproject — PRJ + (E|D|N) + one uppercase letter + digits
    //                (PRJEB / PRJNA / PRJDB)
    //   study      — (E|D|S) + RP + at least six digits (ERP / DRP / SRP)
    // Both patterns are anchored and case-sensitive, so a run / sample /
    // experiment accession — or a value that merely contains a valid
    // accession — is rejected. Returns the value when valid; throws
    // IllegalArgumentException naming the offending value so a bad
    // --accession aborts at startup before any network access, rather
    // than surfacing as an obscure fastq-dl error mid-run.
    def bioproject
    bioproject = value ==~ /^PRJ(E|D|N)[A-Z][0-9]+$/
    def study
    study = value ==~ /^(E|D|S)RP[0-9]{6,}$/
    if ( !bioproject && !study ) {
        throw new IllegalArgumentException(
            "--accession must be a bioproject (PRJEB/PRJNA/PRJDB) or study " +
            "(ERP/DRP/SRP) accession, got '${value}'")
    }
    return value
}


def parse_accessions(value) {
    // [S97]: normalise --accession into a list of accession strings. The
    // CLI form is a single accession or a comma-separated list; a
    // nextflow.config may instead supply a Groovy list. Trims each entry
    // and drops empties (so a trailing comma is harmless). Returns [] for
    // an unset value.
    if ( value == null ) {
        return []
    }
    def raw
    raw = ( value instanceof List )
        ? value.collect { it.toString() }
        : value.toString().split(',') as List
    return raw.collect { it.trim() }.findAll { it }
}


def read_bounded_line(reader, int max_chars = 65536) {
    // [S94]: read at most `max_chars` characters from `reader`, stopping
    // at the first newline. Bounds memory — and, for a gzip stream, how
    // much of it is decompressed — so a crafted input whose first line is
    // gigabytes long, or a decompression bomb whose first "line" inflates
    // without bound, cannot OOM the launcher during the startup header
    // sniffs ([S70] samplesheet profile / [S73] reference format). The
    // 64 KiB cap dwarfs any real FASTA or CSV header, so a legitimate
    // header is never truncated. Returns null on immediate EOF (empty
    // input); otherwise the line without its trailing newline (a trailing
    // carriage return is stripped so a CRLF-terminated header reads the
    // same as an LF one), matching BufferedReader.readLine() for the short
    // headers these sniffs read.
    // A single bounded read pulls at most `max_chars` characters out of
    // the (decompressed) stream — never the whole thing — so no explicit
    // loop is needed and a huge first line or a decompression bomb cannot
    // be materialised. We then cut at the first newline.
    def cb = java.nio.CharBuffer.allocate(max_chars)
    def n = reader.read(cb)
    if ( n < 0 ) {
        return null
    }
    cb.flip()
    def chunk = cb.toString()
    def nl = chunk.indexOf('\n')
    def line = ( nl >= 0 ) ? chunk.substring(0, nl) : chunk
    if ( line.endsWith('\r') ) {  // CRLF — strip the carriage return too
        line = line.substring(0, line.length() - 1)
    }
    return line
}


def reference_first_header(ref_file, boolean gzipped) {
    // [S73] helper: return the first line of a reference fasta (its FASTA
    // header), transparently decompressing gzip. Reads a single line —
    // a FASTA header is line 1 — using the same withReader idiom as
    // samplesheet_profile(). bzip2 is not handled here (the caller skips
    // `.bz2`).
    def header
    if ( gzipped ) {
        def stream
        stream = new java.util.zip.GZIPInputStream(ref_file.newInputStream())
        header = stream.withReader { reader -> read_bounded_line(reader) }
    } else {
        header = ref_file.withReader { reader -> read_bounded_line(reader) }
    }
    return header
}


def check_reference_format(value, String expected) {
    // [S73]: sniff the first FASTA header of a supplied reference and
    // verify it matches `expected` ('stampa' | 'sintax'). Returns the
    // value unchanged when valid (or unsniffable); throws
    // IllegalArgumentException naming the flag on a format mismatch.
    //   - stampa: `>id <space-separated lineage>` (header has whitespace)
    //   - sintax: `>id;tax=d:...,p:...;`           (header carries `tax=`)
    // A missing file is left for the [S47] presence assert / file()
    // staging; a `.bz2` reference is skipped (no pure-Groovy bzip2
    // decompressor) with a warning.
    def flag
    flag = ( expected == 'sintax' ) ? 'reference_dataset_sintax' : 'reference_dataset'
    def path_str
    path_str = normalize_path(value).toString()
    def ref_file
    ref_file = file(path_str)
    if ( !ref_file.exists() ) {
        return value
    }
    if ( path_str.endsWith('.bz2') ) {
        // [S134]: at most 73 characters (80 columns with "WARN: ")
        log.warn("--${flag}: bzip2 file, startup format check skipped")
        return value
    }
    def header
    header = reference_first_header(ref_file, path_str.endsWith('.gz'))
    if ( header == null || !header.startsWith('>') ) {
        throw new IllegalArgumentException(
            "--${flag} does not look like a FASTA file (first non-blank " +
            "line is not a '>' header): ${value}")
    }
    def body
    body = header.substring(1)
    if ( expected == 'sintax' ) {
        if ( !body.contains('tax=') ) {
            throw new IllegalArgumentException(
                "--${flag} must be sintax-formatted (header " +
                "'>id;tax=d:...,p:...;'); its first header carries no " +
                "'tax=' annotation: ${header}")
        }
    } else if ( !(body =~ /\s/) ) {
        throw new IllegalArgumentException(
            "--${flag} must be stampa-formatted (header " +
            "'>id <space-separated lineage>'); its first header has no " +
            "lineage after the id: ${header}")
    }
    return value
}


def check_majority_reference(value) {
    // [S111]: the majority step looks up each accession of the
    // comma-separated `references` column, so a comma inside a
    // --reference_dataset accession (the header text before the first
    // whitespace, e.g. a hybrid `id;tax=d:...,p:...;` token, [S64])
    // cannot be resolved and would crash the run at its last step.
    // Reads only the first header, like check_reference_format() [S73];
    // a missing file or a `.bz2` reference is left alone (the [S73]
    // check already warned about the latter). Returns the value
    // unchanged when valid; throws IllegalArgumentException otherwise.
    def path_str
    path_str = normalize_path(value).toString()
    def ref_file
    ref_file = file(path_str)
    if ( !ref_file.exists() || path_str.endsWith('.bz2') ) {
        return value
    }
    def header
    header = reference_first_header(ref_file, path_str.endsWith('.gz'))
    if ( header == null || !header.startsWith('>') ) {
        return value
    }
    def accession
    accession = header.substring(1).split(/\s/, 2)[0]
    if ( accession.contains(',') ) {
        throw new IllegalArgumentException(
            "--majority_assignment cannot use this --reference_dataset: " +
            "its accessions contain commas (a hybrid 'id;tax=...; " +
            "lineage' header?), which the majority step cannot look up " +
            "in the comma-separated references list. Use a plain " +
            "stampa-formatted reference: ${header}")
    }
    return value
}


def reference_check_gate(report, summary) {
    // [S117] (D22): publish the check_reference report to logs/part_c/
    // ourselves, synchronously, so it is on disk even when the caller
    // then stops the run (a publishDir copy could be cut short by the
    // abort). Returns [status, message]: status is the summary's first
    // line ('clean' | 'warning' | 'error'), message the rest, with the
    // report's task-local name replaced by its published path.
    def target
    target = file("${log_dir('part_c')}/${report.name}")
    target.parent.mkdirs()
    report.copyTo(target)
    def lines
    lines = summary.readLines()
    def message
    message = lines.drop(1).join('\n').replace(report.name, target.toString())
    return [lines[0], message]
}


def validate_params() {
    // Order-independent parameter guards, run once at the top of the
    // entry workflow (after the --help short-circuit) so an invalid value
    // aborts immediately with a clear message instead of surfacing as an
    // obscure tool error mid-pipeline. Mode-specific requirements
    // (fastq_folder / primers / reference datasets) stay inline in the
    // entry workflow because they depend on the selected run mode.

    // [S02]/[S70]/[S48]: the five input-mode selectors are mutually
    // exclusive. Setting more than one is ambiguous (the dispatcher would
    // silently pick one and drop the rest), so abort up-front naming the
    // ones that were set. Subsumes the earlier --input-vs-folder check
    // ([S70]).
    def mode_selectors = [
        occurrence_table   : params.occurrence_table,
        representatives_fasta: params.representatives_fasta,
        input              : params.input,
        fasta_folder       : params.fasta_folder,
        fastq_folder       : params.fastq_folder,
        accession          : params.accession,
    ]
    def selectors_set
    selectors_set = mode_selectors
        .findAll { _name, value -> value }
        .collect { name, _value -> "--${name}" }
    assert selectors_set.size() <= 1 :
        "the input-mode selectors are mutually exclusive; set at most one " +
        "of --occurrence_table / --representatives_fasta / --input / " +
        "--fasta_folder / --fastq_folder / --accession, got: ${selectors_set}"

    // [S133]: --fastq_recursive and --pool_fastq_by_folder both change
    // how --fastq_folder is scanned. Combined, a recursive pooling scan
    // would turn fastq_fail/ barcodes, work/ subfolders or nested
    // folders into samples, so they are mutually exclusive; with
    // --input there is no folder scan for them to change.
    assert !(coerce_bool(params.fastq_recursive) && coerce_bool(params.pool_fastq_by_folder)) :
        "--fastq_recursive and --pool_fastq_by_folder are mutually " +
        "exclusive; --pool_fastq_by_folder already reads the subfolders " +
        "of --fastq_folder"
    ['fastq_recursive', 'pool_fastq_by_folder'].each { name ->
        assert !(params.input && coerce_bool(params[name])) :
            "--${name} only applies to the --fastq_folder scan and cannot " +
            "be combined with --input"
    }

    // [S98]: validate every --accession entry up-front (a pure param
    // check, no network) so a bad accession aborts at startup naming the
    // offending value rather than surfacing as an obscure fastq-dl error
    // mid-download.
    parse_accessions(params.accession).each { check_accession_format(it) }

    // [S71]: --results_folder is a deprecated alias for --outdir. Warn
    // once at startup when it is the active output root.
    if ( !params.outdir && params.results_folder ) {
        // [S134]: at most 73 characters (80 columns with "WARN: ")
        log.warn("--results_folder is deprecated, use --outdir")
    }

    // [S139] (D26): --no_trimming is a deprecated alias of
    // --skip_trimming. The two must agree when both are given; a given
    // --no_trimming (any value) logs a deprecation warning ([S134]).
    def trimming
    trimming = trimming_switch(params.no_trimming, params.skip_trimming)
    if ( trimming.error ) {
        throw new IllegalArgumentException(trimming.error)
    }
    if ( params.no_trimming != null ) {
        log.warn("--no_trimming is deprecated, use --skip_trimming")
    }

    // [S138] (D26): with --skip_mumu the similarity-search knobs have no
    // effect; a non-default value stops the run (the [S102] rule).
    def mumu_error
    mumu_error = skip_mumu_error(params.skip_mumu, [
        similar_id:        params.similar_id,
        similar_query_cov: params.similar_query_cov,
        similar_maxhits:   params.similar_maxhits,
    ])
    if ( mumu_error ) {
        throw new IllegalArgumentException(mumu_error)
    }

    // [S58]/[S61]/[S65]/[S63]/[S72]: the per-value type / enum / range
    // checks (--publish_mode, --taxonomy_method, --hash_function,
    // --join_padding_length, and the numeric ranges) are declared in
    // nextflow_schema.json and enforced by validateParameters(), which
    // the entry workflow calls *before* this function. The guards that
    // remain here are cross-parameter or file-content checks the schema
    // cannot express.

    // [S66]: majority assignment recomputes a per-OTU taxonomy from the
    // reference accessions listed in the `references` column. Only the
    // stampa method populates that column ([S50] leaves it at the NA
    // placeholder), so --majority_assignment is incompatible with
    // --taxonomy_method=sintax. Fail fast before any process is wired.
    assert !(coerce_bool(params.majority_assignment) && params.taxonomy_method == 'sintax') :
        "--majority_assignment requires --taxonomy_method=stampa " +
        "(sintax leaves the references column unpopulated)"

    // [S48]/[S66]: majority assignment recomputes a per-OTU taxonomy from
    // the assigned occurrence table. Fasta-input Part C
    // (--representatives_fasta) produces no occurrence table, so there is
    // nothing to compute a majority on. Fail fast rather than silently
    // ignore the flag.
    assert !(coerce_bool(params.majority_assignment) && params.representatives_fasta) :
        "--majority_assignment cannot be combined with --representatives_fasta " +
        "(fasta-input Part C produces no occurrence table to compute a " +
        "per-OTU majority on)"

    // [S102]/D20: --recluster_id is the master switch for the optional
    // post-mumu re-clustering pass; --recluster_iddef only tunes that
    // pass. Setting --recluster_iddef to a non-default value while
    // --recluster_id is unset would silently do nothing, so abort naming
    // the switch. The `2` mirrors the recluster_iddef default declared in
    // nextflow.config's params block (a user who explicitly passes the
    // default value is harmless and not flagged).
    if ( params.recluster_id == null && params.recluster_iddef != 2 ) {
        throw new IllegalArgumentException(
            "--recluster_iddef requires --recluster_id (the re-clustering " +
            "master switch): set --recluster_id to a real in (0, 1] to " +
            "enable the optional post-mumu re-clustering pass, or leave " +
            "--recluster_iddef at its default.")
    }

    // [S73]: sniff the header of each supplied reference so a swapped /
    // mis-formatted file aborts now rather than producing empty or wrong
    // assignments mid-pipeline. Format-only — presence is mode-specific
    // ([S47]). Kept last (after the numeric guards) so a more specific
    // value error still wins.
    if ( params.reference_dataset ) {
        check_reference_format(params.reference_dataset, 'stampa')
    }
    if ( params.reference_dataset_sintax ) {
        check_reference_format(params.reference_dataset_sintax, 'sintax')
    }
    // [S111]: majority assignment needs comma-free accessions.
    if ( coerce_bool(params.majority_assignment) && params.reference_dataset ) {
        check_majority_reference(params.reference_dataset)
    }
}


def resource_size_warnings(profile, dataset_size_gb) {
    // [S79]: the slurm profile scales the dataset-bound steps off
    // --dataset_size_gb; when that hint is unset the steps fall back to
    // fixed defaults that can be far too small for a large run and OOM
    // mid-pipeline. Return a startup warning for the unset hint so a
    // forgotten flag surfaces immediately instead of as a kill deep in
    // the run. Pure (no params / no `workflow` access) so it is
    // unit-testable; the entry workflow reads `workflow.profile` + params
    // and prints whatever this returns. The resource tiers only exist
    // under `-profile slurm`, so outside it this is silent. The
    // taxonomic-assignment steps follow their reference file instead
    // ([S141]), so D28 dropped the --reference_size_gb warning.
    def warnings = []
    if ( !profile || !profile.toString().tokenize(',').contains('slurm') ) {
        return warnings
    }
    if ( !dataset_size_gb ) {
        // [S134]: at most 73 characters (80 columns with "WARN: ")
        warnings << "--dataset_size_gb unset: big datasets may run out of memory"
    }
    return warnings
}


def reference_size_deprecation(reference_size_gb) {
    // [S142] (D28): --reference_size_gb is deprecated. It still
    // overrides the memory the assignment steps compute from their
    // reference file ([S141]); when set, return one startup warning
    // (null otherwise). [S134]: at most 73 characters.
    if ( !reference_size_gb ) {
        return null
    }
    return "--reference_size_gb is deprecated: memory now follows the reference file"
}


def slurm_account_requirement_error(require_account, slurm_account) {
    // [S92]: a cluster profile may set params.require_slurm_account=true
    // when the site rejects jobs that are not charged to a project (the
    // abims profile does). Return an error message naming --slurm_account
    // when the requirement is in force but no account is set, so the run
    // aborts at startup instead of letting every sbatch bounce mid-run;
    // return null when the requirement is off or the account is supplied.
    // Pure (no params / no `workflow` access) so it is unit-testable; the
    // entry workflow reads params.require_slurm_account + params.slurm_account
    // and throws whatever this returns.
    if ( !require_account ) {
        return null
    }
    if ( slurm_account && slurm_account.toString().trim() ) {
        return null
    }
    return "--slurm_account is required on this cluster (the active profile " +
        "sets require_slurm_account): pass your project, e.g. " +
        "--slurm_account jedi_meta."
}


def empty_table_warning(label, summary, thresholds) {
    // [S135] (D24): turn the FILTER: line that
    // bin/build_filtered_contingency_table.py prints on stderr into a
    // short console warning ([S134], at most 73 characters) and a detail
    // line for .nextflow.log. Returns [] when clusters were kept (or no
    // FILTER: line is found), otherwise [console line, detail line].
    // Pure (no params access) so it is unit-testable; part_B and
    // part_B_shadow pass the run's thresholds.
    def line
    line = summary.toString().readLines().find { it.startsWith('FILTER:') }
    if ( !line ) {
        return []
    }
    def counts
    counts = line.substring('FILTER:'.size()).tokenize(' ').collectEntries { field ->
        def parts = field.split('=', 2)
        [(parts[0]): parts[1] as long]
    }
    if ( counts.kept > 0 ) {
        return []
    }
    def console_line
    console_line = "${label} is empty, details in .nextflow.log".toString()
    if ( counts.clusters == 0 ) {
        return [console_line, "${label} is empty: no cluster reached the filter".toString()]
    }
    def detail
    detail = "${label} is empty: 0 of ${counts.clusters} clusters kept; " +
        "rejected by chimera status (not N): ${counts.chimera}, " +
        "by --max_ee ${thresholds.max_ee}: ${counts.max_ee}, " +
        "by --min_abundance ${thresholds.min_abundance} and " +
        "--min_spread ${thresholds.min_spread}: ${counts.abundance_spread} " +
        "(a cluster can fail several filters); " +
        "noisy reads (e.g. Nanopore) may need relaxed thresholds"
    return [console_line, detail.toString()]
}


def vsearch_version_error(raw) {
    // [S136] (D25): vsearch older than 2.32.0 defaults --fastq_qmax to
    // 41 and aborts on higher quality scores ([S106]). Read the first
    // MAJOR.MINOR[.PATCH] token of `vsearch --version`'s first line and
    // compare it, number by number, to the minimum. Returns null when
    // the version is recent enough, an error message otherwise. The
    // minimum is the oldest version the workflow works with; it does
    // not follow the [S69] pin.
    def minimum = [2, 32, 0]
    def advice = "Use -profile conda or a container profile (e.g. -profile apptainer)."
    def matcher
    matcher = ( raw ?: '' ).toString() =~ /(\d+)\.(\d+)(?:\.(\d+))?/
    if ( !matcher.find() ) {
        return "vsearch version could not be read (is vsearch installed?); " +
            "nf-metabarcoding needs vsearch ${minimum.join('.')} or newer. ${advice}".toString()
    }
    def found
    found = [matcher.group(1), matcher.group(2), matcher.group(3) ?: '0'].collect { it as int }
    def comparison
    comparison = [found, minimum].transpose().collect { pair -> pair[0] <=> pair[1] }.find { it != 0 } ?: 0
    if ( comparison >= 0 ) {
        return null
    }
    return ("vsearch ${matcher.group(0)} found, but nf-metabarcoding needs vsearch " +
        "${minimum.join('.')} or newer (older versions reject quality scores " +
        "above 41). ${advice}").toString()
}
