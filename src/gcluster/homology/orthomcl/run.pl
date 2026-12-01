#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib $FindBin::Bin;
use OrthoMCL_analysis;
my ($blast,$proteomes,$res,$cutoff,$threads,$blastp,$makeblastdb,$mcl,$inflation,$backend) = @ARGV;
die "Usage: run.pl blast proteomes results cutoff threads search make_db mcl inflation [blastp|diamond]\n" unless defined $inflation;
OrthoMCL_analysis::orthoMCL($blast,$proteomes,$res,'all',$cutoff,$threads,$blastp,$makeblastdb,$mcl,$inflation,$backend || 'diamond');
