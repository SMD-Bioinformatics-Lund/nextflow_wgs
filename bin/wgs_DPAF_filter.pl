#!/usr/bin/perl
use strict;
use warnings;
use IO::Handle ();

@ARGV == 1 or die "Usage: $0 input.vcf[.gz]\n";
my ($path) = @ARGV;
my $vcf;
if ($path =~ /\.gz\z/) {
    open($vcf, '-|', 'gzip', '-dc', '--', $path) or die "Cannot start gzip for $path: $!\n";
} else {
    open($vcf, '<', $path) or die "Cannot open $path: $!\n";
}

my ($total, $kept) = (0, 0);
my %removed = (dp => 0, missing_ad => 0, low_ad => 0, low_af => 0);
my $column_count;

while (my $line = <$vcf>) {
    if ($line =~ /^#/) {
        $column_count = 1 + ($line =~ tr/\t//) if $line =~ /^#CHROM\t/;
        print $line or die "Cannot write VCF header: $!\n";
        next;
    }

    $total++;
    $line =~ s/\r?\n\z//;
    my @fields = split /\t/, $line, -1;
    die "Invalid sample column count at $path line $.\n"
        if @fields < 10 || (defined $column_count && @fields != $column_count);
    my $locus = "$fields[0]:$fields[1]";
    die "Expected a biallelic record at $locus, found ALT=$fields[4]\n"
        if $fields[4] eq '.' || $fields[4] eq '' || $fields[4] =~ /,/;

    my @format = split /:/, $fields[8];
    my %idx;
    for my $i (0 .. $#format) {
        die "Duplicate FORMAT/$format[$i] at $locus\n" if exists $idx{$format[$i]};
        $idx{$format[$i]} = $i;
    }
    for my $tag (qw(GT AD DP)) {
        die "Missing FORMAT/$tag at $locus\n" unless exists $idx{$tag};
    }

    # Count the first failure per record, but validate every sample.
    my $reason;
    for my $i (9 .. $#fields) {
        my @sample = split /:/, $fields[$i], -1;
        my $where = "$locus sample " . ($i - 8);
        die "Invalid FORMAT values at $where\n" if !@sample || @sample > @format;
        # Trailing sample fields can be omitted in a VCF.
        my $gt = $sample[$idx{GT}] // '.';
        my $ad = $sample[$idx{AD}] // '.';
        my $dp = $sample[$idx{DP}] // '.';
        die "Invalid GT '$gt' at $where\n" unless $gt =~ /\A[01.](?:[|\/][01.])*\z/;
        die "Invalid DP '$dp' at $where\n" unless $dp eq '.' || $dp =~ /\A[0-9]+\z/;

        my $alt_depth;
        if ($ad ne '.') {
            my @depths = split /,/, $ad, -1;
            die "Expected two AD values at $where, found '$ad'\n" unless @depths == 2;
            for my $depth (@depths) {
                die "Invalid AD '$ad' at $where\n" unless $depth eq '.' || $depth =~ /\A[0-9]+\z/;
            }
            $alt_depth = $depths[1] unless $depths[1] eq '.';
        }

        next if defined $reason;
        if ($dp eq '.' || $dp == 0) {
            $reason = 'dp';
        } elsif ($gt =~ /1/) {  # Validated above: the only allele indices are 0 and 1.
            if (!defined $alt_depth) {
                $reason = 'missing_ad';
            } elsif ($alt_depth < 3) {
                $reason = 'low_ad';
            } elsif ($alt_depth / $dp < 0.2) {
                $reason = 'low_af';
            }
        }
    }

    if (defined $reason) {
        $removed{$reason}++;
    } else {
        $kept++;
        print "$line\n" or die "Cannot write VCF record at $locus: $!\n";
    }
}

die "Cannot read $path: $!\n" if $vcf->error;
close($vcf) or die "Cannot close input $path: " . ($? ? "gzip failed (status $?)" : $!) . "\n";
close(STDOUT) or die "Cannot finish writing VCF: $!\n";

print STDERR <<SUMMARY;
Total variants processed: $total
Variants retained: $kept
Removed due to missing or zero DP: $removed{dp}
Removed due to missing ALT depth: $removed{missing_ad}
Removed due to ALT depth < 3: $removed{low_ad}
Removed due to VAF < 0.2: $removed{low_af}
SUMMARY
