"""Exercise the native CNDB track reader in a text-mode VMD process."""
import gzip

import h5py
import pytest

from test_native_range import launcher, range_server, run_vmd


@pytest.mark.parametrize("compressed", [False, True])
def test_native_peak_overlap_and_rank(launcher, tmp_path, compressed):
    # Scores in column five are used only for peaks without column seven.
    # The highest positive signal wins and ties share the upper rank.
    bed = (b"track name=example\r\n# synthetic data\n"
           b"chr2\t0\t100\tx\t1000\n"
           b"1\t0\t10\tx\t2\n"
           b"Chr1\t19\t21\t\t999\t.\t8\t-1\t-1\t0\n"
           b"chr1\t13\t14\tx\t6\t.\n"
           b"chr1\t30\t40\ty\t4\t.\n"
           b"chr1\t40\t50\tz\t900\t.\t0")
    path = tmp_path / ("test.bed.gz" if compressed else "test.bed")
    path.write_bytes(gzip.compress(bed) if compressed else bed)
    fields = run_vmd(launcher, tmp_path, str(path), """
        set d [::cndb::_track $env(SOURCE) chr1 {{1 10} {11 20} {21 30} {40 31} {41 50}} peaks]
        puts "LEVELS=[dict get $d levels]"
        puts "SIGNALS=[dict get $d signals]"
        puts "N=[dict get $d nonzero]"
        set d [::cndb::_track $env(SOURCE) 1 {{101 200}} peaks]
        puts "OUTSIDE=[dict get $d nonzero] [dict get $d levels]"
        if {![catch {::cndb::_track $env(SOURCE) chrX {{1 10}} peaks} reason]} {
            error "Missing chromosome accepted"
        }
        puts "MISSING=$reason"
    """)
    assert fields["LEVELS"] == "3 9 9 5 0"
    assert list(map(float, fields["SIGNALS"].split())) == [2, 8, 8, 4, 0]
    assert fields["N"] == "4"
    assert fields["OUTSIDE"] == "0 0"
    assert "matching chromosome" in fields["MISSING"]


def test_local_track_format_switch_and_bed_scores(launcher, tmp_path):
    # BED12 thickStart is deliberately *opposite* to the score ranking.
    bed6 = ["chr1\t0\t100\ta\t900\t+", "chr1\t100\t200\tb\t10\t+"]
    bed12 = [f"{row}\t{start}\t{start+100}\t0\t1\t100,\t0," for row, start in zip(bed6, [0, 100])]
    peaks = [f"{row}\t{x}\t-1\t-1" for row, x in zip(bed6, [3, 22])]
    (tmp_path / "score.bed").write_text("\n".join(bed6))
    (tmp_path / "blocks.bed.gz").write_bytes(gzip.compress("\n".join(bed12).encode()))
    (tmp_path / "chip.broadPeak").write_text("\n".join(peaks))
    (tmp_path / "chip.narrowPeak.gz").write_bytes(gzip.compress(
        "\n".join(row + "\t15" for row in peaks).encode()))
    (tmp_path / "values.bedGraph").write_text("chr1\t0\t100\t2.5\nchr1\t100\t200\t9")
    run_vmd(launcher, tmp_path, "/", """
        foreach {file signals ranks} {
            values.bedGraph     {2.5 9.0}    {5 9}
            score.bed           {900.0 10.0} {9 5}
            chip.broadPeak      {3.0 22.0}   {5 9}
            blocks.bed.gz       {900.0 10.0} {9 5}
            chip.narrowPeak.gz  {3.0 22.0}   {5 9}
        } {
            set kind [::cndb::tracks::localKind $file Auto]
            set data [::cndb::_track $file chr1 {{1 100} {101 200}} $kind]
            if {[dict get $data signals] ne $signals || [dict get $data levels] ne $ranks} {
                error "Incorrect score or rank for $file ($kind): $data"
            }
        }
        foreach {file choice kind} {
            ENCFF695QMG.bed.gz Auto peaks
            ENCFF960LQQ.bed.gz Auto peaks
            blocks.BED12 Auto bed
            peaks.bed.gz Peaks peaks
            values.tsv bedGraph bedgraph
            chip.narrowPeak.gz BED bed
        } {
            if {[::cndb::tracks::localKind $file $choice] ne $kind} {error "Wrong format for $file"}
        }
        foreach unknown {signal.tsv ENCFF999XYZ.bed.gz} {
            if {![catch {::cndb::tracks::localKind $unknown Auto}]} {error "Guessed $unknown"}
        }
    """)


def test_native_bedgraph_nested_and_unsorted(launcher, tmp_path):
    path = tmp_path / "signal.bedGraph"
    path.write_text("browser position chrX:1-100\n"
                    "track type=bedGraph\n"
                    "chrX 0 5 -1\n"
                    "chrX 91 92 1.5\n"
                    "X\t16777217\t16777218\t2.5\n")
    fields = run_vmd(launcher, tmp_path, str(path), """
        set bins {{16777218 16777218} {1 100} {3 5} {16777217 16777217} {92 92} {1 100}}
        set d [::cndb::_track $env(SOURCE) x $bins bedgraph]
        puts "LEVELS=[dict get $d levels]"
        puts "SIGNALS=[dict get $d signals]"
        puts "N=[dict get $d nonzero]"
    """)
    assert fields["LEVELS"] == "9 7 0 0 7 7"
    assert list(map(float, fields["SIGNALS"].split())) == [2.5, 1.5, 0, 0, 1.5, 1.5]
    assert fields["N"] == "4"


def test_native_track_rejects_invalid_input(launcher, tmp_path):
    valid = b"chr1\t0\t10\tname\t42\n"
    (tmp_path / "valid.bed").write_bytes(valid)
    for name, payload in {
        "truncated.gz": gzip.compress(valid)[:-5],
        "plain.gz": valid,
        "binary.bed": valid + b"\0",
        "overlong.bed": valid + b"#" * 65537,
        "empty.bed": b"",
        "backwards.bed": valid + b"chr1\t10\t2\tx\t1",
        "invalid.bed": valid + b"chr1\t1\t2\tx\tNaN",
        "short.bed": valid + b"chr1\t1\t2",
    }.items():
        (tmp_path / name).write_bytes(payload)
    run_vmd(launcher, tmp_path, str(tmp_path), """
        set f [file join $env(SOURCE) valid.bed]
        ::cndb::_track $f chr1 {{1 10}} peaks
        foreach name {. nonexistent truncated.gz plain.gz binary.bed overlong.bed
                      empty.bed backwards.bed invalid.bed short.bed} {
            if {![catch {::cndb::_track [file join $env(SOURCE) $name] chr1 {{1 10}} peaks}]} {
                error "Invalid file accepted $name"
            }
        }
        foreach positions {{} {{-1 2}} {{0 0}} {{1 2 3}} {{x 1}} {{18446744073709551616 1}}} {
            if {![catch {::cndb::_track $f chr1 $positions peaks}]} {
                error "Invalid intervals accepted $positions"
            }
        }
        foreach format {unknown bedgraph} {
            if {![catch {::cndb::_track $f chr1 {{1 10}} $format}]} {
                error "Invalid format accepted $format"
            }
        }
    """)


def test_native_exact_coordinates_and_fallback(launcher, tmp_path):
    # Both sites round to 16777216 in VMD float32 beta/occupancy.
    # A one-base peak should affect only the second site, even over HTTP.
    (tmp_path / "single.bed").write_text("chr1\t16777216\t16777217\tpeak\t5\n")
    (tmp_path / "sites.ndb").write_text(
        "CHROM 1 A1 A 1 0 0 0 16777216 16777216\n"
        "CHROM 2 B1 A 2 1 0 0 16777217 16777217\nEND\n"
    )
    for name, first in {"exact": 16777216, "fractional": 0.5, "too_large": 2**53 + 1,
                        "negative": -1, "absent": None}.items():
        with h5py.File(tmp_path / f"{name}.cndb", "w") as hdf:
            hdf["1"] = [[0, 0, 0], [1, 0, 0]]
            hdf["types"] = [1, 2]
            if first is not None:
                hdf["genomic_position"] = [[first, first], [16777217, 16777217]]
    with range_server(tmp_path / "exact.cndb") as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            foreach source [list sites.ndb exact.cndb $env(SOURCE)] {
                set session [::cndb::_source open $source /]
                set structure [$session structure]
                set genomic [dict get $structure genomic]
                if {$genomic ne {{16777216 16777216} {16777217 16777217}}} {
                    error "Inexact intervals for $source: $genomic"
                }
                set data [::cndb::_track single.bed chr1 $genomic peaks]
                lappend ranks [dict get $data levels]
                $session close
            }
            puts "RANKS=$ranks"
            foreach source {fractional.cndb too_large.cndb negative.cndb absent.cndb} {
                set session [::cndb::_source open $source /]
                set structure [$session structure]
                if {[dict get $structure genomic] ne {} || [dict get [$session frame 0] observed] != 2} {
                    error "Invalid fallback for $source"
                }
                $session close
            }
        """)
    assert fields["RANKS"] == "{0 9} {0 9} {0 9}"


def test_local_track_and_source_matching(launcher, tmp_path):
    path = tmp_path / "local-chr1.ndb"
    path.write_text("CHROM 1 A1 A 1 0 0 0 1 10\nCHROM 2 B1 A 2 1 0 0 11 20\nEND\n")
    (tmp_path / "signal.bed").write_text("chr1\t9\t10\tpeak\t5\n")
    run_vmd(launcher, tmp_path, str(path), """
        set m [mol new $env(SOURCE) waitfor all]
        display update ui
        set scale [colorinfo scale method]
        set t [::cndb::tracks::local $m signal.bed chr1 peaks]
        if {[dict get $t levels] ne {9 0}} {error "Wrong genomic mapping"}
        if {![catch {::cndb::tracks::local $m signal.bed chr2 peaks}]} {error "Wrong chromosome"}
        ::cndb::tracks::overlay $m $t
        if {[colorinfo scale method] ne $scale} {error "Changed global scale"}
        mol delete $m
        if {[info exists ::cndb::tracks::active($m)] ||
            [info exists ::cndb::tracks::positions($m)]} {error "Molecule data leaked"}

        # Verify the embedded associations offline and exercise preflight checks.
        set model https://encode-public.s3.amazonaws.com/2023/02/02/4f20cd70-8d00-4794-88f0-9cd6ecbbf059/ENCFF837YND.cndb
        set ::cndb::tracks::origin(99) [list $model replica1_chr1]
        set choices [dict get [::cndb::tracks::metadata 99] choices]
        set entry [lsearch -inline [dict keys $choices] *ENCFF695QMG*]
        if {$entry eq ""} {error "Missing A673 CTCF"}
        lassign [dict get $choices $entry] target peak bytes url
        set fake https://example.invalid/ENCFF837YND.cndb
        set ::cndb::tracks::origin(99) [list $fake replica1_chr1]
        if {[dict size [dict get [::cndb::tracks::metadata 99] choices]]} {error "Unknown model"}
        foreach bad [list [string map {https http} $url] "$url?query" "$url/../test" $fake] {
            if {![catch {::cndb::_peakdata $bad $bytes} why] ||
                ![string match "Expected a direct HTTPS*" $why]} {error "Unexpected URL accepted"}
        }
        foreach n {-1 5 8388609 4.2} {
            if {![catch {::cndb::_peakdata $url $n}]} {error "Wrong size accepted"}
        }
    """)


def test_assay_selection_and_bigwig_validation(launcher, tmp_path):
    run_vmd(launcher, tmp_path, "/", """
        foreach {id expected} {ENCFF026DPP {A P R} ENCFF577IVZ {P R}} {
            set path [lindex [dict values [::cndb::panel::encodeMatches $id]] 0]
            set ::cndb::tracks::origin(99) [list $path replica2_chr1]
            set choices [dict get [::cndb::tracks::metadata 99] choices]
            set kinds [lmap entry [dict values $choices] {lindex $entry 4}]
            if {[lsort -unique $kinds] ne $expected} {error "Wrong assay match for $id"}
        }
        foreach strand {+ -} {
            if {[lsearch -glob [dict keys $choices] "RNA-seq $strand rep *"] < 0} {
                error "Missing RNA strand"
            }
        }
        foreach invalid {{https://example.invalid/file.bigWig 100} {x 0} {x 9999999999} {x}} {
            if {![catch {::cndb::_track $invalid chr1 {{1 10}} bigwig}]} {error "Invalid URL accepted"}
        }
    """)


def test_ndb_assembly_and_catalog_integrity(launcher, tmp_path):
    run_vmd(launcher, tmp_path, "/", """
        set base https://ndb.rice.edu/d/Mello_etal_2026_GM12878_500-frames
        set ::cndb::tracks::origin(99) [list $base/GM12878-chr01-500-frames.cndb /]
        set meta [::cndb::tracks::metadata 99]
        if {[dict get $meta chr] ne "chr1" || ![string match *hg19* [dict get $meta context]]} {
            error "Incorrect NDB assembly or chromosome"
        }
        set labels [dict keys [dict get $meta choices]]
        foreach acc {ENCFF473RXY ENCFF816AHV ENCFF584NAD ENCFF435ICE} {
            if {[lsearch -glob $labels *$acc*] < 0} {error "Missing NDB track $acc"}
        }
        set ::cndb::tracks::origin(99) [list https://example.org/GM12878-chr01-500-frames.cndb /]
        if {[dict size [dict get [::cndb::tracks::metadata 99] choices]]} {error "Untrusted origin"}
        set before $::cndb::catalog::ndb
        if {![catch {::cndb::catalog::setNdb {../bad.cndb https://other.test/x.cndb}}] ||
            $before ne $::cndb::catalog::ndb} {error "Bad catalog replaced fallback"}
        ::cndb::catalog::setNdb {study/chr21.cndb study/chr21.cndb}
        if {[dict values $::cndb::catalog::ndb] ne "https://ndb.rice.edu/d/study/chr21.cndb"} {error "Invalid link"}
    """)
