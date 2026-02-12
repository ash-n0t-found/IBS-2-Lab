def read_fasta(filename):
    seq = ""
    with open("gene.fna", "r") as f:
        for line in f:
            if not line.startswith(">"):
                seq += line.strip()
    return seq

sequence = read_fasta("gene.fna")

def score_residue(res):
    return 2 if res in {'G','C'} else 1

k = 3
best_score = -1

def branch(start, current, score_so_far):
    global best_score
    
    length = len(current)
    
    if length > 0:
        print(f"{length}-mer:", current, "Score:", score_so_far)
    
    if length == k:
        if score_so_far > best_score:
            best_score = score_so_far
        return
    
    remaining = k - length
    max_possible = score_so_far + remaining*2
    
    if max_possible < best_score:
        return   # pruning happens here
    
    next_char = sequence[start + length]
    branch(start, current + next_char, score_so_far + score_residue(next_char))

for i in range(len(sequence) - k + 1):
    branch(i, "", 0)

print("\nBest score:", best_score)

