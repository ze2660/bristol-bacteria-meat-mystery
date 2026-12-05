from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# Read the representative DNA sequences selected in R.
sequences = list(SeqIO.parse("representative_sequences_final.fasta", "fasta"))
aa_sequences = []

for record in sequences:
    dna_seq = record.seq

    # Display the sequence ID, length, and first and last triplets.
    print(record.id, len(dna_seq), "bases")
    print("First codon:", dna_seq[:3])
    print("Last codon:", dna_seq[-3:])

    # Use the original sequence and its reverse complement
    # to examine three reading frames on each strand.

    strands = [
        ("+", dna_seq),
        ("-", dna_seq.reverse_complement()),
    ]

    for direction, strand in strands:
        for frame in range(3):

            # Shift the start position and trim any incomplete final codon.
            frame_dna = strand[frame:]
            complete_length = len(frame_dna) - len(frame_dna) % 3
            protein = frame_dna[:complete_length].translate(table=11)

            # Split the translation at stop codons to find the longest
            # uninterrupted amino acid segment in this frame.
            fragments = str(protein).split("*")
            longest_in_frame = max(fragments, key=len)

            # Report the longest segment and the total stop count for this frame.
            print(
                f"Frame {direction}{frame + 1}: "
                f"{len(longest_in_frame)} aa, {protein.count('*')} stop codons"
            )

    print()

    # Frame +1 gave the longest segment in all five sequences.
    # Validate and translate it using bacterial code 11.
    selected_protein = dna_seq.translate(table=11, cds=True)

    # Keep the original sequence ID in the protein FASTA record.
    aa_record = SeqRecord(
        selected_protein,
        id=record.id,
        description="frame +1",
    )
    aa_sequences.append(aa_record)
# Write the predicted proteins to a FASTA file for BLASTP.
number_saved = SeqIO.write(aa_sequences, "predicted_proteins_final.fasta", "fasta")
print("Protein sequences saved:", number_saved)
