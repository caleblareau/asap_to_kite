import sys 
import glob
import gzip

from optparse import OptionParser
from os import path

from pysam import FastxFile, FastxRecord

opts = OptionParser()
usage = "usage: %prog [options] [inputs] Script to reformat raw sequencing \ndata from CellRanger-ATAC demultiplexing to a format \ncompatible with kite (kallisto|bustools)"
opts = OptionParser(usage=usage)

opts.add_option(
	"--fastqs", "-f",
	help="Path of folder created by mkfastq or bcl2fastq; can be comma separated that will be collapsed into one output.")
opts.add_option(
	"--sample", "-s",
	help="Prefix of the filenames of FASTQs to select; can be comma separated that will be collapsed into one output")
opts.add_option(
	"--id", "-o", default = "asap2kite",
	help="A unique run id, used to name output.")
opts.add_option(
	"--conjugation", "-j", default = "TotalSeqA", choices = ['TotalSeqA', 'TotalSeqB'],
	help="String specifying antibody conjugation; either TotalSeqA (default) or TotalSeqB")
opts.add_option(
	"--no-rc-R2", '-r', action="store_true", default = False,
	help="By default, the reverse complement of R2 (barcode) is performed (when sequencing with, for example, the NextSeq). Throw this flag to keep R2 as is-- no reverse complement (rc).")
options, arguments = opts.parse_args()

folder_of_fastqs = options.fastqs
sample_name = options.sample
out = options.id
rc_R2 = not (options.no_rc_R2)
conjugation = options.conjugation
print("\nASAP-to-kite, version 2\n")

# Fail if bad string
if((conjugation == "TotalSeqA") or conjugation == "TotalSeqB"):
	print("Found conjugation method: " + conjugation + "\n")
else:
	sys.exit("Conjugation not found: " + conjugation + "; please supply one of TotalSeqA or TotalSeqB")


print("User specified options: ")
print(options)

#----------
# Functions - I/O
#----------

# Function to verify R1/R2/R3 are present for nominated samples
def verify_sample_from_R1(list_of_R1s):
	verified_R1s = []
	for R1file in list_of_R1s:
		R2file = R1file.replace("_R1_001.fastq.gz", "_R2_001.fastq.gz")
		R3file = R1file.replace("_R1_001.fastq.gz", "_R3_001.fastq.gz")
		if(path.exists(R2file) and path.exists(R3file)):
			verified_R1s.append(R1file)
	return(verified_R1s)

# identify all sequencing data that should be parsed for conversion
def parse_directories(folder_of_fastqs):
	list_folders = folder_of_fastqs.split(",")
	list_samples = sample_name.split(",")

	all_R1s = []
	
	# Look into all supplied folders for specific files:
	for path_to_folder in list_folders:
		
		# Look at all of the possible sample names
		for sample_name_one in list_samples:
			matching_R1s = glob.glob(path_to_folder+"/*" + sample_name_one + "*" + "_R1_001.fastq.gz")
			for file in matching_R1s:
				all_R1s.append(file)
	verified_R1s = verify_sample_from_R1(all_R1s)
	return(verified_R1s)

# Import files
R1s_for_analysis = parse_directories(folder_of_fastqs)

# Process through iterator
def batch_iterator(iterator, batch_size):
	entry = True  # Make sure we loop once
	while entry:
		batch = []
		while len(batch) < batch_size:
			try:
				entry = iterator.__next__()
			except StopIteration:
				entry = None
			if entry is None:
				# End of file
				break
			batch.append(entry)
		if batch:
			yield batch


def asap_to_kite_pysam(
	R1file: str, R2file: str, R3file: str,
	outfq1file: str, outfq2file: str,
	conjugation: str, rc_r2: bool):
	old_chars = "ACGT"
	replace_chars = "TGCA"
	tab = str.maketrans(old_chars,replace_chars)
	r1_write_str = []
	r2_write_str = []
	match conjugation:
		case 'TotalSeqB':
			with(
				FastxFile(R2file) as in_r2_fh,
				FastxFile(R3file) as in_r3_fh):
					for one_r2, one_r3 in zip(in_r2_fh, in_r3_fh):
						if one_r2.name == one_r3.name:
							if rc_r2 is True:
								out_r1_fxr = FastxRecord(
									name=one_r2.name,
									quality=one_r2.quality[::-1] + one_r3.quality[0:10] + one_r3.quality[25:35],
									sequence=
										one_r2.sequence.translate(tab)[::-1] + one_r3.sequence[0:10] + one_r3.sequence[25:34])
							else:
								out_r1_fxr = FastxRecord(
									name=one_r2.name,
									quality=one_r2.quality + one_r3.quality[25:35],
									sequence=
										one_r2.sequence + one_r3.sequence[25:35])
							out_r2_fxr = FastxRecord(
								name=one_r2.name,
								quality=one_r3.quality[10:25],
								sequence=one_r3.sequence[10:25]
							)
							r1_write_str.append(str(out_r1_fxr))
							r2_write_str.append(str(out_r2_fxr))
						else:
							raise ValueError
		case 'TotalSeqA':
			with(
				FastxFile(R1file) as in_r1_fh,
				FastxFile(R2file) as in_r2_fh,
				FastxFile(R3file) as in_r3_fh):
					for one_r1 , one_r2, one_r3 in zip(in_r1_fh, in_r2_fh, in_r3_fh):
						if ((one_r2.name == one_r1.name) and (one_r1.name == one_r3.name)):
							if rc_r2 is True:
								out_r1_fxr = FastxRecord(
									name=one_r2.name,
									quality=one_r2.quality[::-1] + one_r1.quality[0:10],
									sequence=one_r2.sequence.translate(tab)[::-1] + one_r1.sequence[0:10]
								)
							else:
								out_r1_fxr = FastxRecord(
									name=one_r2.name,
									quality=one_r2.quality + one_r1.quality[0:10],
									sequence=one_r2.sequence + one_r1.sequence[0:10]
								)
							out_r2_fxr = one_r3
							r1_write_str.append(str(out_r1_fxr))
							r2_write_str.append(str(out_r2_fxr))
						else:
							raise ValueError
	with(
		gzip.open(outfq1file, 'at') as out_r1_fh,
		gzip.open(outfq2file, 'at') as out_r2_fh
	):
		out_r1_fh.writelines([a + "\n" for a in r1_write_str])
		out_r2_fh.writelines([a + "\n" for a in r2_write_str])

# Main loop -- process input reads and write out the processed fastq files
print("\nProcessing these fastq samples: ")
for r in R1s_for_analysis:
	print(r.replace("_R1_001.fastq.gz", ""))

outfq1file = out + "_R1.fastq.gz"
outfq2file = out + "_R2.fastq.gz"
for R1file in R1s_for_analysis:
	R2file = R1file.replace("_R1_001.fastq.gz", "_R2_001.fastq.gz")
	R3file = R1file.replace("_R1_001.fastq.gz", "_R3_001.fastq.gz")

	asap_to_kite_pysam(
		R1file = R1file, R2file = R2file, R3file = R3file,
		outfq1file = outfq1file, outfq2file = outfq2file,
		conjugation = conjugation, rc_r2 = rc_R2
	)
print("\nDone!\n")
