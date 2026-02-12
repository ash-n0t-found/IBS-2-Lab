from collections import Counter

def read_fasta(filename):
    seq = ""
    with open("protein.faa", "r") as f:
        for line in f:
            if not line.startswith(">"):
                seq += line.strip()
    return seq

protein_sequence = read_fasta("protein.faa")
print("Protein length:", len(protein_sequence))

mass_table = {
    'G':57,'A':71,'S':87,'P':97,'V':99,
    'T':101,'C':103,'I':113,'L':113,
    'N':114,'D':115,'K':128,'Q':128,
    'E':129,'M':131,'H':137,'F':147,
    'R':156,'Y':163,'W':186
}

peptide = protein_sequence[:6]   # smaller = cleaner output
print("Target peptide:", peptide)


def linear_spectrum(peptide):
    prefix_mass = [0]
    for aa in peptide:
        prefix_mass.append(prefix_mass[-1] + mass_table[aa])
    
    spectrum = [0]
    for i in range(len(peptide)):
        for j in range(i+1, len(peptide)+1):
            spectrum.append(prefix_mass[j] - prefix_mass[i])
    
    return sorted(spectrum)

spectrum = linear_spectrum(peptide)


def score(peptide, spectrum):
    spec_counter = Counter(spectrum)
    pep_spec = Counter(linear_spectrum(peptide))
    return sum(min(spec_counter[m], pep_spec[m]) for m in pep_spec)


def expand(peptides):
    return [p + aa for p in peptides for aa in mass_table]


def trim_with_scores(leaderboard, spectrum, N):
    scored = [(p, score(p, spectrum)) for p in leaderboard]
    scored.sort(key=lambda x: x[1], reverse=True)
    
    print("\nTop candidates before trimming:")
    for p, s in scored[:5]:
        print(p, "Score:", s)
    
    if len(scored) <= N:
        return scored
    
    cutoff = scored[N-1][1]
    trimmed = [item for item in scored if item[1] >= cutoff]
    
    print("Leaderboard size after trim:", len(trimmed))
    return trimmed


def leaderboard_cyclopeptide_sequencing(spectrum, N):
    leaderboard = [""]
    leader_peptide = ""
    parent_mass = max(spectrum)
    iteration = 1
    
    while leaderboard:
      
        print("Iteration:", iteration)
        iteration += 1
        
        leaderboard = expand(leaderboard)
        new_board = []
        
        for pep in leaderboard:
            mass = sum(mass_table[aa] for aa in pep)
            
            if mass == parent_mass:
                if score(pep, spectrum) > score(leader_peptide, spectrum):
                    leader_peptide = pep
            
            if mass <= parent_mass:
                new_board.append(pep)
        
        scored_board = trim_with_scores(new_board, spectrum, N)
        leaderboard = [p for p, s in scored_board]
    
    return leader_peptide


result = leaderboard_cyclopeptide_sequencing(spectrum, N=10)


print("FINAL RESULT")
print("Reconstructed Peptide:", result)
print("Original Peptide:     ", peptide)
