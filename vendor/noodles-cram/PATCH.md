# noodles-cram 0.102.0, patched

Copy of noodles-cram 0.102.0 (crates.io, MIT license, see LICENSE) with two changes. First, in
`src/io/reader/container/slice.rs`: the MD5 of a slice is not checked when the reference given for it
contains the byte 0. A FASTA never contains it, so with a reference FASTA nothing changes.

brca12-wgs reads CRAM without a reference FASTA by giving every chromosome in full length from the
CRAM header: the GRCh38 sequence built into the program where it is known, byte 0 elsewhere. Slices
inside the known part are checked as before (a CRAM of another reference is refused); reads inside
it get their exact bases. Outside, positions, CIGAR, flags and mapping quality are exact; read bases
taken from the reference or substituted on it are byte 0 there. The
program counts depth there only and refuses any other use of a read with byte 0 in its bases.

Second change, in `src/record/sequence/iter.rs`: a substitution on a reference byte 0 decodes to
byte 0 (not to a base from the N row of the substitution matrix), so that the program's check for
byte 0 also catches substituted bases outside the built-in part.
