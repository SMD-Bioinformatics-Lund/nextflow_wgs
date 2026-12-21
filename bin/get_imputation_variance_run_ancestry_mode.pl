#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long;
use File::Basename;
use POSIX qw(locale_h);
setlocale(LC_NUMERIC, "C");

my ($vcf_file, $match_file, $info_json, $pgs_txt, $pop_sim, $ref_prs, $out_file);
GetOptions(
    'v|vcf=s'       => \$vcf_file,
    'm|match=s'     => \$match_file,
    'j|info-json=s' => \$info_json,
    'p|pgs-txt=s'   => \$pgs_txt,
    's|pop-sim=s'   => \$pop_sim,
    'r|ref-prs=s'   => \$ref_prs,
    'o|output=s'    => \$out_file
) or die;

die "Usage: $0 -v <vcf.gz> -m <match.gz> -j <info.json.gz> -p <pgs.txt.gz> -s <popsimilarity.txt.gz> [-r <local_ref_prs.txt[.gz]>] [-o <out>]\n"
    if !$vcf_file || !$match_file || !$info_json || !$pgs_txt || !$pop_sim;

$out_file ||= basename($vcf_file) =~ s/\..*//r . "_prs_report.tsv";

sub open_c {
    my $f = shift;
    my $fh;
    if ($f =~ /\.gz$/) {
        open($fh, "gzip -dc $f |") or die "Cannot open $f: $!";
    } else {
        open($fh, "<", $f) or die "Cannot open $f: $!";
    }
    return $fh;
}

# 1. Resolve Assigned Pop & Top 3 Ancestries
my $pop_fh = open_c($pop_sim);
my @pop_cols = split("\t", <$pop_fh> =~ s/\r?\n//r);
my ($pop_idx) = grep { $pop_cols[$_] eq 'MostSimilarPop' } 0..$#pop_cols;
my @rf_ids = grep { $pop_cols[$_] =~ /^RF_P_/ } 0..$#pop_cols;
my $assigned_pop = "EUR";
my @top_ancestries;

while (<$pop_fh>) {
    next if /^reference/;
    chomp;
    $_ =~ s/\r//g;
    my @row = split("\t");
    $assigned_pop = $row[$pop_idx];
    my %rf = map { ($pop_cols[$_] =~ s/^RF_P_//r) => ($row[$_] || 0.0) } @rf_ids;
    my @sorted = sort { $rf{$b} <=> $rf{$a} } keys %rf;
    push(@top_ancestries, sprintf("%s (%.1f%%)", $_, $rf{$_} * 100)) for @sorted[0..2];
    last;
}
close($pop_fh);
my $top3_str = join(", ", grep { defined } @top_ancestries) || "N/A";

# 2. Extract Sample Stats from PGS file
my $pgs_fh = open_c($pgs_txt);
my @pgs_cols = split("\t", <$pgs_fh> =~ s/\r?\n//r);
my ($sum_i, $zn2_i, $pct_i) = map {
    my $t = $_;
    (grep { $pgs_cols[$_] eq $t } 0..$#pgs_cols)[0]
} qw(SUM Z_norm2 percentile_MostSimilarPop);

my ($m, $official_zn2, $pm_1khp) = (0, 0, 0);
while (<$pgs_fh>) {
    next if /^reference/;
    my @row = split("\t", s/\r?\n//r);
    ($m, $official_zn2, $pm_1khp) = @row[$sum_i, $zn2_i, $pct_i];
    last;
}
close($pgs_fh);

# 3. Calculate Denominator & Parse VCF Matrix Layout
my $match_fh = open_c($match_file);
<$match_fh>;
my $matched_count = 0;
while (<$match_fh>) {
    next if /^\s*$/ || /^row_nr/;
    my @r = split(",", s/\r?\n//r);
    $matched_count++ if scalar(@r) >= 22 && lc($r[21]) eq 'matched' && lc($r[17]) ne 'true' && lc($r[16]) eq 'true';
}
close($match_fh);
my $n = $matched_count;

my (%vcf_ds, %vcf_gp, %vcf_ref, %vcf_alt);
my $vcf_fh = open_c($vcf_file);
while (<$vcf_fh>) {
    next if /^#/;
    my @p = split("\t", s/\r?\n//r);
    next if scalar(@p) < 10;
    my $key = ($p[0] =~ s/^chr//r) . "_" . $p[1];
    next if exists $vcf_ds{$key};
    ($vcf_ref{$key}, $vcf_alt{$key}) = (uc($p[3]), uc($p[4]));
    my @fk = split(":", $p[8]);
    my @fv = split(":", $p[9]);
    for my $i (0 .. $#fk) {
        $vcf_ds{$key} = $fv[$i] if $fk[$i] eq 'DS';
        $vcf_gp{$key} = $fv[$i] if $fk[$i] eq 'GP';
    }
}
close($vcf_fh);

# 4. Imputation Variance Engine Math
my $v = 0.0;
$match_fh = open_c($match_file);
<$match_fh>;
while (<$match_fh>) {
    next if /^\s*$/ || /^row_nr/;
    my @arr = split(",", s/\r?\n//r);
    next if scalar(@arr) < 22 || lc($arr[21]) ne 'matched' || lc($arr[17]) eq 'true' || lc($arr[16]) ne 'true';
    my $key = ($arr[2] =~ s/^chr//r) . "_" . $arr[3];
    if (exists $vcf_ds{$key} && defined $vcf_ds{$key} && $vcf_ds{$key} ne '.' && defined $vcf_gp{$key} && $vcf_gp{$key} ne '.') {
        my @gp = split(",", $vcf_gp{$key});
        if (scalar(@gp) >= 3) {
            my $eg = $vcf_ds{$key} + 0.0;
            my $vg = $gp[1] + 4.0 * $gp[2] - ($eg * $eg);
            $vg = 0.0 if $vg < 0;
            if (uc($arr[11]) eq $vcf_alt{$key} || uc($arr[11]) eq $vcf_ref{$key}) {
                $v += ($arr[6] + 0.0) * ($arr[6] + 0.0) * $vg;
            }
        }
    }
}
close($match_fh);

# 5A. Boundaries & 1KHP Population Percentile Mapping
my $sd   = sqrt($v);
my $low  = sprintf("%.6f", $m - (1.96 * $sd));
my $high = sprintf("%.6f", $m + (1.96 * $sd));

my $json_fh = open_c($info_json);
my (@percentiles_arr, $in_target_pop, $in_array) = ((), 0, 0);
while (<$json_fh>) {
    $in_target_pop = 1 if /"$assigned_pop":/;
    $in_array = 1 if $in_target_pop && /"percentiles": \[/;
    if ($in_array && /\]/) {
        ($in_array, $in_target_pop) = (0, 0);
        last;
    }
    if ($in_array) {
        my $val = s/[,[:space:]]//gr;
        push(@percentiles_arr, $val + 0.0) if $val =~ /^-?\d/;
    }
}
close($json_fh);

my ($pl_1khp, $ph_1khp) = (0, 0);
my $idx_l = scalar(@percentiles_arr);
if ($idx_l > 0) {
    my ($cl, $ch) = (0, 0);
    for (@percentiles_arr) {
        $cl++ if $_ <= $low;
        $ch++ if $_ <= $high;
    }
    $pl_1khp = ($cl / $idx_l) * 100;
    $ph_1khp = ($ch / $idx_l) * 100;
}
my $status_1khp = (($ph_1khp - $pl_1khp) > 15.0) ? "UNSTABLE" : "STABLE";

# 5B. Local Reference Cohort Mapping (if provided)
my ($pm_local, $pl_local, $ph_local, $status_local, $local_n) = ("NA", "NA", "NA", "NA", 0);
if ($ref_prs) {
    my $ref_fh = open_c($ref_prs);
    my ($cm, $cl, $ch) = (0, 0, 0);
    while (<$ref_fh>) {
        next if /^\s*$/ || /^#/;
        s/\r?\n//g;
        next unless /^-?\d/;
        my $val = $_ + 0.0;
        $local_n++;
        $cm++ if $val <= $m;
        $cl++ if $val <= $low;
        $ch++ if $val <= $high;
    }
    close($ref_fh);

    if ($local_n > 0) {
        my $raw_pm = ($cm / $local_n) * 100;
        my $raw_pl = ($cl / $local_n) * 100;
        my $raw_ph = ($ch / $local_n) * 100;
        $pm_local     = sprintf("%.2f", $raw_pm);
        $pl_local     = sprintf("%.2f", $raw_pl);
        $ph_local     = sprintf("%.2f", $raw_ph);
        $status_local = (($raw_ph - $raw_pl) > 15.0) ? "UNSTABLE" : "STABLE";
    }
}

# 6. Structurally Sorted Outputs
open(my $out_fh, ">", $out_file) or die $!;
print $out_fh "variants_matched,prs_sum,gp_accuracy_sd,gp_accuracy_ci_low,gp_accuracy_ci_high,rank_ci_low_1khp,rank_ci_high_1khp,status_1khp,pct_1khp,rank_ci_low_local,rank_ci_high_local,status_local,pct_local,local_ref_n,z_norm2,assigned_pop,top_3_ancestries\n";
printf $out_fh "%d,%.6f,%.6f,%.6f,%.6f,%.2f,%.2f,%s,%.2f,%s,%s,%s,%s,%d,%.6f,%s,\"%s\"\n",
    $n, $m, $sd, $low, $high, $pl_1khp, $ph_1khp, $status_1khp, $pm_1khp, $pl_local, $ph_local, $status_local, $pm_local, $local_n, $official_zn2, $assigned_pop, $top3_str;
close($out_fh);

print "\n--- PRS REPORT [$out_file] ---\n";
print "[ DATA QUALITY & IMPUTATION ACCURACY ]\n";
printf "Matched Variants        : %d\n", $n;
printf "Score (prs_sum)         : %.5f\n", $m;
printf "GP Accuracy SD          : %.6f\n", $sd;
printf "GP Accuracy 95%% CI      : [ %s , %s ]\n", $low, $high;
print "--------------------------------------------------------\n";
print "[ GEOGRAPHIC ANCESTRY & 1KHP REFERENCE ]\n";
printf "Assigned Pop Anchor     : %s\n", $assigned_pop;
printf "Top 3 Components        : %s\n", $top3_str;
printf "Continuous Z_norm2      : %.5f\n", $official_zn2;
printf "1KHP Risk Rank          : %.2f%%\n", $pm_1khp;
printf "1KHP Rank 95%% CI        : [ %.2f%% , %.2f%% ] (%s)\n", $pl_1khp, $ph_1khp, $status_1khp;
print "--------------------------------------------------------\n";
print "[ LOCAL REFERENCE COHORT ]\n";
if ($local_n > 0) {
    printf "Local Reference Size    : %d\n", $local_n;
    printf "Local Risk Rank         : %s%%\n", $pm_local;
    printf "Local Rank 95%% CI       : [ %s%% , %s%% ] (%s)\n\n", $pl_local, $ph_local, $status_local;
} else {
    print "Local Reference         : Not provided (use -r <file>)\n\n";
}
