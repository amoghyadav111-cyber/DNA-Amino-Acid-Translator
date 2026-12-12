import re
import streamlit as st

CODON_TABLE = {
    "TTT": ("Phe", "F"), "TTC": ("Phe", "F"),
    "TTA": ("Leu", "L"), "TTG": ("Leu", "L"), "CTT": ("Leu", "L"),
    "CTC": ("Leu", "L"), "CTA": ("Leu", "L"), "CTG": ("Leu", "L"),
    "ATT": ("Ile", "I"), "ATC": ("Ile", "I"), "ATA": ("Ile", "I"),
    "ATG": ("Met", "M"),
    "GTT": ("Val", "V"), "GTC": ("Val", "V"), "GTA": ("Val", "V"), "GTG": ("Val", "V"),
    "TCT": ("Ser", "S"), "TCC": ("Ser", "S"), "TCA": ("Ser", "S"),
    "TCG": ("Ser", "S"), "AGT": ("Ser", "S"), "AGC": ("Ser", "S"),
    "CCT": ("Pro", "P"), "CCC": ("Pro", "P"), "CCA": ("Pro", "P"), "CCG": ("Pro", "P"),
    "ACT": ("Thr", "T"), "ACC": ("Thr", "T"), "ACA": ("Thr", "T"), "ACG": ("Thr", "T"),
    "GCT": ("Ala", "A"), "GCC": ("Ala", "A"), "GCA": ("Ala", "A"), "GCG": ("Ala", "A"),
    "TAT": ("Tyr", "Y"), "TAC": ("Tyr", "Y"),
    "TAA": ("STOP", "*"), "TAG": ("STOP", "*"), "TGA": ("STOP", "*"),
    "CAT": ("His", "H"), "CAC": ("His", "H"),
    "CAA": ("Gln", "Q"), "CAG": ("Gln", "Q"),
    "AAT": ("Asn", "N"), "AAC": ("Asn", "N"),
    "AAA": ("Lys", "K"), "AAG": ("Lys", "K"),
    "GAT": ("Asp", "D"), "GAC": ("Asp", "D"),
    "GAA": ("Glu", "E"), "GAG": ("Glu", "E"),
    "TGT": ("Cys", "C"), "TGC": ("Cys", "C"),
    "TGG": ("Trp", "W"),
    "CGT": ("Arg", "R"), "CGC": ("Arg", "R"), "CGA": ("Arg", "R"),
    "CGG": ("Arg", "R"), "AGA": ("Arg", "R"), "AGG": ("Arg", "R"),
    "GGT": ("Gly", "G"), "GGC": ("Gly", "G"), "GGA": ("Gly", "G"), "GGG": ("Gly", "G"),
}

VALID_BASES = {"A", "T", "C", "G", "U"}
COMPLEMENT_MAP = str.maketrans("ATCG", "TAGC")
SAMPLE_SEQ = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"


def clean_sequence(raw_text: str) -> tuple[str, bool]:
    """Strips FASTA headers/whitespace and converts RNA 'U' to DNA 'T'."""
    lines = [line for line in raw_text.splitlines() if not line.strip().startswith(">")]
    cleaned = re.sub(r"\s+", "", "".join(lines)).upper()
    is_rna = "U" in cleaned
    dna_equivalent = cleaned.replace("U", "T")
    return dna_equivalent, is_rna


def reverse_complement(dna_seq: str) -> str:
    """Returns the reverse complement of a DNA strand."""
    return dna_seq.translate(COMPLEMENT_MAP)[::-1]


def translate_frame(dna_seq: str, offset: int = 0, stop_at_stop: bool = True) -> tuple[str, str]:
    """Translates a DNA sequence starting at a given frame offset, stopping at the first STOP codon."""
    usable_len = len(dna_seq) - ((len(dna_seq) - offset) % 3)
    three_list = []
    one_list = []

    for i in range(offset, usable_len, 3):
        codon = dna_seq[i : i + 3]
        aa_three, aa_one = CODON_TABLE[codon]
        three_list.append(aa_three)
        one_list.append(aa_one)
        if stop_at_stop and aa_three == "STOP":
            break

    return " - ".join(three_list), "".join(one_list)


st.set_page_config(page_title="DNA / RNA to Amino Acid Translator", page_icon="🧬")
st.title("🧬 DNA & RNA to Amino Acid Translator")
st.write("Enter a **DNA** (`A, T, C, G`) or **RNA** (`A, U, C, G`) sequence.")

if "seq_input" not in st.session_state:
    st.session_state.seq_input = ""

col1, col2, _ = st.columns([1.2, 1, 3])
with col1:
    if st.button("Load Sample"):
        st.session_state.seq_input = SAMPLE_SEQ
with col2:
    if st.button("Clear"):
        st.session_state.seq_input = ""

seq_input = st.text_area(
    "Enter Sequence (supports raw text or FASTA)",
    key="seq_input",
    placeholder="Example: ATGGCCGGCTAA or AUGGCCGGCUAA",
    height=130,
)

six_frame_mode = st.checkbox(
    "Enable 6-Frame Translation (Forward & Reverse Complement; ignores multiple-of-3 rule)"
)

if st.
