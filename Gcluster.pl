#!/usr/bin/env perl
use strict; use warnings; use FindBin; use File::Spec;
my $conf = "$FindBin::Bin/program_paths.conf";
for(my $i=0;$i<@ARGV;$i++) { if($ARGV[$i] eq '--config' && defined $ARGV[$i+1]) {$conf=$ARGV[$i+1]} elsif($ARGV[$i]=~/^--config=(.+)$/) {$conf=$1} }
open my $fh,'<',$conf or die "Cannot read $conf: $!"; my %cfg;
while(<$fh>) { chomp; s/\r$//; next unless /^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.*?)\s*$/; my ($k,$v)=($1,$2); $v=~s/^(['"])(.*)\1$/$2/; $v=~s/\$\{GCLUSTER_HOME\}/$FindBin::Bin/g; $cfg{$k}=$v; } close $fh;
my $python=$ENV{GCLUSTER_PYTHON} || $cfg{PYTHON} || die 'PYTHON is not configured'; my @cmd=($python);
if(($cfg{PYTHON_MODE}||'direct') eq 'conda') { my $env=$cfg{PYTHON_ENV}||''; my $prefix=$cfg{PYTHON_PREFIX}||''; die 'Configure exactly one PYTHON_ENV/PYTHON_PREFIX' if (!$env && !$prefix)||($env && $prefix); @cmd=($cfg{CONDA}||'conda','run','--no-capture-output',($env?('-n',$env):('-p',$prefix)),$python); }
exec @cmd, "$FindBin::Bin/bin/gcluster_cli.py", @ARGV or die "python: $!";
