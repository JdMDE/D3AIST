#!/usr/bin/perl
use strict;
use warnings;
use 5.010;
use JSON::MaybeXS qw(encode_json decode_json);
use Data::Dumper;
use Scalar::Util qw(blessed reftype);

($#ARGV==1) || die("Usage:\n   $0 [json_gene_panel] [csv_gene_panel]\n");

my $inpcontent;
if (-e $ARGV[0])
{
 $inpcontent=`cat $ARGV[0]`;
}
else
{
 die("Cannot open file $ARGV[0] to read.\n");
}

open(G," > $ARGV[1]") || die("Cannot open file $ARGV[1] to write.\n");
my $outtree = decode_json($inpcontent);

print  G "Codeword        Gene_coverage   Category        id      name    descriptor\n";
my $var=$outtree->{"payload"}{"targets"};
my %entry;
my $datadesc;
my $gc;
my $cat;
my $id;
my $name;
my $cw;
foreach my $item(@$var)
{
 %entry=%$item;
 $datadesc=$entry{'type'}->{'descriptor'};
 $gc=$entry{'info'}->{'gene_coverage'};
 $cat=$entry{'source'}->{'category'};
 $id=$entry{'type'}->{'data'}->{'id'};
 $name=$entry{'type'}->{'data'}->{'name'};
 $cw=$entry{'codewords'}[0];
 if (!($datadesc =~ /deprec/))
 {
  if (defined($id))
  {
   print G "$cw\t$gc\t$cat\t$id\t$name\t$datadesc\n";
  }
  else
  {
   print G "$cw\t$gc\t$cat\t\t$name\t$datadesc\n";
  }
 }
}

close(G);

