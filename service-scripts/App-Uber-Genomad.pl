#! /usr/bin/env perl

#
# The BVBRC App wrapper for Genomad
# https://github.com/apcamargo/genomad
#

# Create modified config before any modules load
BEGIN {
    my $temp_config = "/tmp/genomad_config_$$.cfg";
    system("cp", "/opt/p3/deployment/deployment.cfg", $temp_config);
    
    # Fix the kmer directory
    system("sed", "-i", 
           "s|kmer_v2_data_directory.*|kmer_v2_data_directory = /vol/patric3/production/data-images/patric-data-2022-0119/kmer_metadata_v2/|", 
           $temp_config);
    
    # Disable similarity annotation by pointing to non-existent directory
    system("sed", "-i", 
           "s|nr-annotation-directory.*|nr-annotation-directory = /nonexistent|", 
           $temp_config);
           
    # Disable subsystem files
    system("sed", "-i", 
           "s|subsystem-roles.*|subsystem-roles = |", 
           $temp_config);
    system("sed", "-i", 
           "s|subsystem-variants.*|subsystem-variants = |", 
           $temp_config);
    system("sed", "-i", 
           "s|subsystem-reference-data.*|subsystem-reference-data = |", 
           $temp_config);
    system("sed", "-i", 
           "s|subsystem-variant-map.*|subsystem-variant-map = |", 
           $temp_config);
    
    $ENV{KB_DEPLOYMENT_CONFIG} = $temp_config;
    $ENV{KB_SERVICE_NAME} = 'GenomeAnnotation';
}


use Carp::Always;
use Bio::KBase::AppService::AppScript;
use File::Slurp;
use strict;
use Data::Dumper;
use gjoseqlib;
use JSON::XS;


my $db = "/vol/bvbrc/production/application-backend/genomad/genomad_db"; 
my $script = Bio::KBase::AppService::AppScript->new(\&genomad, \&preflight);
$script->run(\@ARGV);

sub preflight
{
    my($app, $app_def, $raw_params, $params) = @_;    
	   
    #
    # Ensure the contigs are valid, and look up their size.
    #

    my $ctg = $params->{input_file};
    $ctg or die "Assembled contigs must be specified\n";
    my $res = $app->workspace->stat($ctg);
    my $size = $res->size;
    $size > 0 or die "Contigs not found\n";
	
	
	# actual usage estimates, wall time will be cushioned.
	# 1MB jobs: ~5–6 minutes (with 8–16 threads).
	# 10MB jobs: ~10 minutes (with 16 threads).
	# 100MB jobs: ~30–35 minutes (with 16-32 threads).
	# 1000MB jobs: ~6 hours (with 16–32 threads).
	# 10GB jobs (extrapolated): expect ~60 hours (2.5 days) with 16–32 threads.

	# Jobs never exceed 25GB mem, but I'm setting this at 32 to have some wiggle room
	# if the database ever gets updated. 
	
	# Genomad does a bad job running in parallel, there is actually a slight degredation of 
	# performance beyond 32 threads. 
	
	my $runtime;
	if ($size < 10000000)
	{
		$runtime = 3600; #1hr wall time for jobs < 10MB
	}
	elsif (($size >= 10000000) && ($size < 100000000))
	{
		$runtime = (3600 * 4); # 4 hr wall time for job < 100MB
	}
	elsif (($size >= 100000000) && ($size < 1000000000))
	{
		$runtime = (3600 * 12); # 12 hr wall time for job 100MB-1GB
	}
	elsif ($size >= 1000000000)
	{
		$runtime = (3600 * 72); # 3 day wall time for job > 1GB
	}
    return { cpu => 16, memory => '32G', runtime => $runtime };
}

sub genomad
{
    my($app, $app_def, $raw_params, $params) = @_;

    print "App-Genomad: ", Dumper($app_def, $raw_params, $params);
	my $threads = $ENV{P3_ALLOCATED_CPU} // 16;
	
    my $input_path = $params->{'input_file'};
    my $input_file = $input_path;
	$input_file =~ s/.+\///g;
	my $prefix = $input_file;
	$prefix =~ s/\..+//g; 
	
	my $folder = $app->result_folder();


    $app->workspace->download_file($input_path,
    				   "$input_file",
				   1 # Use Shock if file is in Shock
				   );

	#ensure input is a fasta file of assembled contigs:
	open my $fh, "<", $input_file or die "could not open fasta file of contigs for vaildation\n";
	my @lines = map { scalar <$fh> } 1..4;
	close $fh;	
	die "Input File is not fasta format.\n" unless $lines[0] =~ /^>/; 
	die "Input file is likley FASTQ format. Assembled contigs are required.\n" if grep { /^\+/ } @lines;  
	die "Not DNA FASTA\n" if grep { !/^>/ && /[^ACGTRYKMSWBDHVN\s]/i } @lines;
	
	
	# Usage: genomad end-to-end [OPTIONS] INPUT OUTPUT DATABASE                                                                   
	my @command;
	my $of = $params->{'output_file'};
	push @command, ("genomad", "end-to-end", "--threads", "$threads"); 
	if ($params->{'cleanup'}){push @command, "--cleanup";}
	if ($params->{'restart'}){push @command, "--restart";}
	if ($params->{'verbose'}){push @command, "--verbose";}
	if ($params->{'lenient-taxonomy'}){push @command, "--lenient-taxonomy";}
	if ($params->{'full-ictv-lineage'}){push @command, "--full-ictv-lineage";}
	if ($params->{'force-auto'}){push @command, "--force-auto";}
    if ($params->{'filtering-preset'}){push @command, "--$params->{'filtering-preset'}";}
    if ($params->{'composition'})
    {	push @command, "--composition";
    	push @command, $params->{'composition'};
    }
	push @command, $input_file;
	push @command, $of;
	push @command, $db;
	
    my $rc = system(@command);   
    die "Failure running genomad" if $rc != 0;
	
	my %tax_ids = (
    "Bunyaviricetes"   => 1980410,
    "Paramyxoviridae"  => 11158,
    "Filoviridae"      => 11266,
    "Pneumoviridae"    => 11244,
    "Orthomyxoviridae" => 11308,
	);
	
	
	#my $app_spec = $self->find_app_spec("GenomeAnnotation");
	#my $app_spec = find_app_spec("GenomeAnnotation");

	
	
	
	my $viral_tsv;
	if (-s "$of/${prefix}_summary/${prefix}_virus_summary.tsv")
	{
		open (IN, "<$input_file"), or warn "could not open fasta file of contigs\n";
		my @seqs = &gjoseqlib::read_fasta(\*IN);
		close IN; 
		my $seqH = {};
		for my $i (0..$#seqs)
		{
			$seqH->{$seqs[$i][0]}->{SEQ} = $seqs[$i][2];
			$seqH->{$seqs[$i][0]}->{ANN} = $seqs[$i][1];
		}
		
		my @keep_seqs = ();
				
		open (IN, "<$of/${prefix}_summary/${prefix}_virus_summary.tsv"), or warn "could not open viral TSV file\n"; 
		while (<IN>)
		{
			chomp;
			my ($id, $len, $topo, $coords, $genes, $code, $score, $fdr, $hallmarks, $enrichment, $tax) = split /\t/; 
			my @labels = split (";", $tax);
			foreach (@labels)
			{
				if ((exists $tax_ids{$_}) && ($len >= 300) && ($len <= 30000))
				{
					unless (-e "$of/Viral_Annotation"){mkdir "$of/Viral_Annotation";}
					my $fn = "$_"."_"."$id";
					$fn =~ s/[^A-Za-z0-9]/_/g;	
					mkdir "$of/Viral_Annotation/$fn"; 
					open (OUT, ">$of/Viral_Annotation/$fn/$fn.contigs.fasta");
					&gjoseqlib::print_alignment_as_fasta(\*OUT, ([$id, $seqH->{$id}->{ANN}, $seqH->{$id}->{SEQ}]));
					close OUT;
					
					$app->workspace->save_file_to_file("$of/Viral_Annotation/$fn/$fn.contigs.fasta", {}, "$folder/Viral_Annotation/$fn/$fn.contigs.fasta", 'contigs', 1);

					#set up the annotation of this bin:
					my $descr = 
					{
						contigs => "$folder/Viral_Annotation/$fn/$fn.contigs.fasta",
						code => 1,
						domain => "Viruses",
						scientific_name=> $_,
						output_path => "$folder/Viral_Annotation/$fn",
						output_file => $fn,
						queue_nowait => 1,
						analyze_quality => 0,
						skip_indexing => 0,
						recipe => "viral-lowvan",
						lowvan_min_contig_length => 300,
						lowvan_max_contig_length => 30000,
						taxonomy_id => $tax_ids{$_},
						enable_debug => 1,
					};
					
					my $json = JSON::XS->new->pretty->canonical();
				
					my $tmp = File::Temp->new;
					print $tmp $json->encode($descr);
					close($tmp);
					my $anno_spec = "app_specs/GenomeAnnotation.json";
					my @cmd = ("App-GenomeAnnotation", "xx", $anno_spec, "$tmp");
					print STDERR "Run annotation: @cmd\n";
					my $start = time;
					my $rc = system(@cmd);
					my $end = time;
					if ($rc != 0)
					{
						warn "Annotation failed with rc=$rc\n";
						next;
					}					
					last; 
				}	
			}
		}
		unless (-e "$of/Viral_Annotation"){print STDERR "No LowVan-supported viral contigs detected\n";}
	}
	else
	{
		print STDERR "No viral contigs discovered\n";
	}
	
	
	
	#I want to concatenate the log files into a single file in the right order so 
	#that it can be kept.  It has some useful info on the run with versions, etc.

	my $cat = "cat $of/${prefix}_annotate.log $of/${prefix}_find_proviruses.log $of/${prefix}_marker_classification.log $of/${prefix}_nn_classification.log $of/${prefix}_aggregated_classification.log $of/${prefix}_summary.log > $of/geNomad_run.stderr";

	my $rc = system($cat);   
    die "Failure concatenating log file" if $rc != 0;
	

	my @to_move = 	opendir (DIR, "$of/${prefix}_summary/");
	my @reorg = grep{$_ !~ /^\./ && $_ !~ /log/ }readdir(DIR); 
	closedir DIR;
	foreach (@reorg)
	{
		if ($_ =~ /\.tsv$/)
		{
			$app->workspace->save_file_to_file("$of/${prefix}_summary/$_", {}, "$folder/$_", 'tsv', 1);
		}
		elsif ($_ =~ /\.faa$/)
		{
			$app->workspace->save_file_to_file("$of/${prefix}_summary/$_", {}, "$folder/$_", 'feature_protein_fasta', 1);
		}
		elsif ($_ =~ /\.fna$/)
		{
			$app->workspace->save_file_to_file("$of/${prefix}_summary/$_", {}, "$folder/$_", 'contigs', 1);
		}
		elsif ($_ =~ /\.json$/)
		{
			$app->workspace->save_file_to_file("$of/${prefix}_summary/$_", {}, "$folder/$_", 'json', 1);
		}
	}

	$app->workspace->save_file_to_file("$of/geNomad_run.stderr", {}, "$folder/geNomad_run.stderr", 'txt', 1);

}



sub find_app_spec
{
    #my($self, $app) = @_;
    my($self, $app) = @_;
    my $top = $ENV{KB_TOP};
    my $specs_deploy = "$top/services/app_service/app_specs";

    my $app_spec;
    
    if (-d $specs_deploy)
    {
	$app_spec = "$specs_deploy/$app.json";
    }
    else
    {
	my @specs_dev = glob("$top/modules/*/app_specs");
	for my $path (@specs_dev)
	{
	    my $s = "$path/$app.json";
	    if (-s $s)
	    {
		$app_spec = $s;
		last;
	    }
	}
	-s $app_spec or 
	    die "cannot find specs file for $app in $specs_deploy or @specs_dev\n";
    }
    -s $app_spec or die "Spec file $app_spec does not exist\n";
    return $app_spec;
}
