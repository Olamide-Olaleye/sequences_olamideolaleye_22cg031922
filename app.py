import streamlit as st
import pandas as pd

# --- NEEDLEMAN-WUNSCH ALIGNMENT LOGIC ---
def run_alignment(seq1, seq2):
    # Standard scoring based on common biological defaults
    gap_penalty = -3
    match_reward = 5
    mismatch_penalty = -1
    
    m, n = len(seq1), len(seq2)
    # Initialize matrix with zeros
    score_matrix = [[0 for _ in range(n + 1)] for _ in range(m + 1)]
    
    # Initialization: S[0,0] = 0
    # Fill top row and left column with gap penalties
    for i in range(1, m + 1):
        score_matrix[i][0] = i * gap_penalty
    for j in range(1, n + 1):
        score_matrix[0][j] = j * gap_penalty
        
    # Fill the matrix using the recursive formula from your image
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            char1, char2 = seq1[i-1], seq2[j-1]
            # w(ai, bj) is match_reward if characters match, else mismatch_penalty
            sub_score = match_reward if char1 == char2 else mismatch_penalty
            
            # S[i,j] is the maximum of the three paths
            score_matrix[i][j] = max(
                score_matrix[i-1][j] + gap_penalty,     # gap from top
                score_matrix[i][j-1] + gap_penalty,     # gap from left
                score_matrix[i-1][j-1] + sub_score      # diagonal (match/mismatch)
            )
    return score_matrix

# --- PROTEIN TRANSLATION LOGIC ---
def translate_dna(dna_sequence):
    # Mapping for DNA/RNA to Amino Acids
    table = {
        'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 'ACA':'T', 'ACC':'T', 
        'ACG':'T', 'ACT':'T', 'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
        'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R', 'CTA':'L', 'CTC':'L', 
        'CTG':'L', 'CTT':'L', 'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
        'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 'CGA':'R', 'CGC':'R', 
        'CGG':'R', 'CGT':'R', 'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
        'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A', 'GAC':'D', 'GAT':'D', 
        'GAA':'E', 'GAG':'E', 'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
        'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S', 'TTC':'F', 'TTT':'F', 
        'TTA':'L', 'TTG':'L', 'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', 
        'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
    }
    
    # Normalize input and handle RNA (Uracil -> Thymine)
    clean_dna = dna_sequence.upper().replace('U', 'T')
    protein_chain = ""
    idx = 0
    
    # Use a while loop to step through sequence in triplets
    while idx <= len(clean_dna) - 3:
        codon = clean_dna[idx : idx + 3]
        aa = table.get(codon, "?")
        if aa == "_": # Handle Stop Codon
            protein_chain += " (STOP)"
            break
        protein_chain += aa
        idx += 3
        
    return protein_chain

# --- WEB GUI (STREAMLIT) ---
st.set_page_config(page_title="DNA Suite", layout="wide")
st.title("🧬 DNA Analysis Tool")

tab1, tab2 = st.tabs(["Needleman-Wunsch Alignment", "Protein Translation"])

with tab1:
    st.header("Best Sequence Alignment")
    st.write("Calculates optimal alignment based on the formula: $s_{i,j} = \\max \{ s_{i-1,j} + w(a_i,-), s_{i,j-1} + w(-,b_j), s_{i-1,j-1} + w(a_i,b_j) \}$")
    
    col_a, col_b = st.columns(2)
    with col_a:
        dna_v = st.text_input("Strand A (Vertical)", "CGGATCAT")
    with col_b:
        dna_h = st.text_input("Strand B (Horizontal)", "CTTACT")
    
    if st.button("Generate Matrix"):
        mat = run_alignment(dna_v, dna_h)
        # Display as a dataframe to mimic the matrix in Screenshot 2026-05-04 172836.png
        df = pd.DataFrame(mat, index=["-"] + list(dna_v), columns=["-"] + list(dna_h))
        st.write("### Scoring Matrix:")
        st.dataframe(df, use_container_width=True)
        st.success(f"Optimal Score: {mat[-1][-1]}")

with tab2:
    st.header("DNA/RNA Translation")
    dna_in = st.text_area("Paste your sequence here:", "ATGGTGCATCTGACTCCTGAGGAGAAG")
    
    if st.button("Translate to Protein"):
        if dna_in:
            result = translate_dna(dna_in)
            st.info(f"Protein Sequence: {result}")
        else:
            st.warning("Please enter a DNA or RNA strand.")