# Taxa mapper

William O’Brien · Submission ID `wobrien`

Run `make run` to compile the Exercise 2 executable. The build needs a C++20
compiler and zlib development files.

```sh
./run build --db DB --inputs FASTA_DIR --accession2taxid MAP --nodes NODES --names NAMES
./run classify --db DB --read1 READS.fastq.gz --out OUTPUT
```

The accession is the first token of each FASTA record header. Build uses the
versioned accession map and `nodes.dmp` to write a database containing the
relevant taxonomy and a sorted index of sampled, strand-independent k-mers.
Each k-mer stores the lowest common ancestor of all mapped reference records
that contain it. Records without a usable taxid supply no evidence. The build
accepts `names.dmp` as required by Exercise 2. Assignments use numeric taxids.

Classify reads each FASTQ record independently. It counts distinct indexed
k-mers and scores each candidate by the votes along its lineage. Tied
candidates are reported at their lowest common ancestor. If that ancestor is
root and human is among the tied candidates, the assignment is human. A read
with too few matches is reported as root (taxid `1`). The output keeps the
input read ID, including any mate suffix.

Both subcommands accept `-j` or `--threads`. Build defaults to 19-base k-mers
and retains about one in four distinct keys. Use `--k` to adjust the length
and `--sample-bits 0` to keep every key in small databases. Classify defaults
to `--min-hits 1`. Use `--help` for the complete options.

The original Exercise 1 source and the legacy `classify` and `tiebreak`
targets are still available.

### Notes from the original read mapper
On this project, I scan the kmers/minimizers from each READ instead of the reference. I can do this because it's one-off prediction. My reasoning is that I'm not interested in any mer that is not in the reads, because a mer not in the reads will not contribute to the voting anyway. This saves a huge amount of space, which actually makes minimizers unneccessary. In fact, the higheset performing run I've had so far was K=L=11 (no minimizer at all). So the database tracks all the mers in the reads, and then scans through the references. The scanning adds reference IDs to the database for each mer. Then, a quick loop through the reads will tally up the reference with the most overlapping mers with the read. Doing this once gives a result with many incorrect references, so I made a python script to sort the references by their number of occurences, returning only the ones with the highest number of matches. The winners are obvious. I then feed those results back into the algorithm, which will ignore all other reference files except the ones in the given subset. Everything is multi-threaded except for the initial scan. I can do 1D in a minute or less if I already have the subset. A run without subset will take about 7-8 minutes, and uses less than 1GB.

I implemented a second scoring process to handle tie breakers (reads have equal # of votes). It weighs mers by their prevalance in the reads. More common kmers get higher weight. It only marginally impacted performance, and unfortunately in the opposite direction. I am considering making the weights based on the reference, which makes more intuitive sense since we want ot know which mers are relevant there. Also minimizers might help if there are small errors in the reads for that scoring. I think the other leaders are randomly selecting and submitting many files, but not sure.

### Contact
Email me at wob@cs.ucla.edu for questions.
