import streamlit as st

CODON_TABLE = {
    "TTT": "Phe", "TTC": "Phe",
    "TTA": "Leu", "TTG": "Leu", "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile",
    "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser", "AGT": "Ser", "AGC": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr",
    "TAA": "STOP", "TAG": "STOP", "TGA": "STOP",
    "CAT": "His", "CAC": "His",
    "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn",
    "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp",
    "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys",
    "TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}

VALID_BASES = {"A", "T", "C", "G"}

st.set_page_config(page_title="DNA to Amino Acid Translator", page_icon="🧬")
st.title("🧬 DNA to Amino Acid Sequence Translator")
st.write("Enter a DNA sequence of **any length that is a multiple of 3** using valid bases **A, T, C, G**.")

dna_input = st.text_area("Enter DNA Sequence", placeholder="Example: ATGGCCGGCTAA", height=120)

if st.button("Translate to Amino Acids"):
    cleaned_seq = dna_input.strip().upper().replace(" ", "").replace("\n", "")

    if not cleaned_seq:
        st.warning("⚠️ WARNING: Empty DNA sequence provided. Enter a sequence whose length is a multiple of 3.")
    else:
        invalid_bases = sorted({base for base in cleaned_seq if base not in VALID_BASES})
        if invalid_bases:
            st.warning(
                f"⚠️ WARNING: Invalid base(s) detected: {', '.join(invalid_bases)}. "
                "DNA sequences can only contain A, T, C, and G, and the length must be a multiple of 3."
            )
        elif len(cleaned_seq) % 3 != 0:
            remainder = len(cleaned_seq) % 3
            st.warning(
                f"⚠️ WARNING: Sequence length ({len(cleaned_seq)} bases) is NOT a multiple of 3 "
                f"(missing {3 - remainder} base(s) to complete the final codon / {remainder} extra base(s)). "
                "This translator only takes sequences that are multiples of 3 so every codon and amino acid is proper."
            )
        else:
            amino_acids = [CODON_TABLE[cleaned_seq[i : i + 3]] for i in range(0, len(cleaned_seq), 3)]
            st.success("Translation successful!")
            st.markdown("**Amino Acid Sequence (Single Row):**")
            st.code(" - ".join(amino_acids), language=None)