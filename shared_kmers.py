import time


def mean(values):
    if not values:
        raise ValueError("mean() requires at least one data point")
    return sum(values) / len(values)


def parse_fasta_two(path):
    """
    Parse a FASTA file containing exactly two sequences.
    Returns (seq1, seq2) as uppercase strings with no whitespace.
    """
    seqs, curr = [], []
    with open(path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if curr:
                    seqs.append(''.join(curr).upper())
                    curr = []
            else:
                curr.append(line)
        if curr:
            seqs.append(''.join(curr).upper())
    if len(seqs) != 2:
        raise ValueError(f'Expected 2 sequences in FASTA, found {len(seqs)}')
    return seqs[0], seqs[1]


def reverse_complement(dna):
    comp = {'A': 'T',
            'T': 'A',
            'C': 'G',
            'G': 'C'}
    out = ''
    for b in reversed(dna):
        out = out + comp[b]
    return out


def shared_kmers_v1(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    len1, len2 = len(seq1), len(seq2)

    out = set()

    # For each kmer found in seq1
    for start1 in range(len1 - k + 1):
        km = seq1[start1:start1 + k]
        # And for each kmer in seq2
        for start2 in range(len2 - k + 1):
            # Get reverse complement of the first one
            rc = reverse_complement(km)
            sub = seq2[start2:start2 + k]
            if sub == km or sub == rc:
                out.add((start1, start2))
    return out


def shared_kmers_v2(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    len1, len2 = len(seq1), len(seq2)

    out = set()

    # For each kmer found in seq1
    for start1 in range(len1 - k + 1):
        km = seq1[start1:start1 + k]
        # Get reverse complement of the first one
        rc = reverse_complement(km)
        # And for each kmer in seq2
        for start2 in range(len2 - k + 1):
            sub = seq2[start2:start2 + k]
            if sub == km or sub == rc:
                out.add((start1, start2))
    return out


def shared_kmers_v3(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    len1, len2 = len(seq1), len(seq2)

    out = set()

    first_kmer_dict = {}
    # For each kmer found in seq1
    for start1 in range(len1 - k + 1):
        km = seq1[start1:start1 + k]
        if km not in first_kmer_dict:
            first_kmer_dict[km] = [start1]
        else:
            first_kmer_dict[km].append(start1)

    for km, start_pos in first_kmer_dict.items():
        # Get reverse complement of the first one
        rc = reverse_complement(km)
        # And for each kmer in seq2
        for start2 in range(len2 - k + 1):
            sub = seq2[start2:start2 + k]
            if sub == km or sub == rc:
                for start in start_pos:
                    out.add((start, start2))
    return out


def shared_kmers_v4(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    out = set()

    def create_kmer_pos_dict(seq, k):
        seq_len = len(seq)
        kmer_dict = {}
        # For each kmer found in seq1
        for start in range(seq_len - k + 1):
            km = seq[start:start + k]
            if km not in kmer_dict:
                kmer_dict[km] = [start]
            else:
                kmer_dict[km].append(start)
        return kmer_dict

    first_kmer_dict = create_kmer_pos_dict(seq1, k)
    sec_kmer_dict = create_kmer_pos_dict(seq2, k)

    for kmer1, start1 in first_kmer_dict.items():
        rc = reverse_complement(kmer1)
        if kmer1 in sec_kmer_dict:
            start2 = sec_kmer_dict[kmer1]
            for pos1 in start1:
                for pos2 in start2:
                    out.add((pos1, pos2))
        if rc in sec_kmer_dict:
            start2 = sec_kmer_dict[rc]
            for pos1 in start1:
                for pos2 in start2:
                    out.add((pos1, pos2))
    return out


def shared_kmers_v5(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    out = set()

    def create_kmer_pos_dict(seq, k):
        seq_len = len(seq)
        kmer_dict = {}
        # For each kmer found in seq1
        for start in range(seq_len - k + 1):
            km = seq[start:start + k]
            if km not in kmer_dict:
                kmer_dict[km] = [start]
            else:
                kmer_dict[km].append(start)
        return kmer_dict

    first_kmer_dict = create_kmer_pos_dict(seq1, k)
    sec_kmer_dict = create_kmer_pos_dict(seq2, k)

    for kmer1, start1 in first_kmer_dict.items():
        rc = reverse_complement(kmer1)
        for kmer_to_check in [kmer1, rc]:
            if kmer_to_check in sec_kmer_dict:
                start2 = sec_kmer_dict[kmer_to_check]
                for pos1 in start1:
                    for pos2 in start2:
                        out.add((pos1, pos2))
    return out


def shared_kmers_v6(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    out = set()

    def get_canonical_form(s):
        r = reverse_complement(s)
        return s if s <= r else r

    def create_kmer_pos_dict(seq, k):
        seq_len = len(seq)
        kmer_dict = {}
        # For each kmer found in seq1
        for start in range(seq_len - k + 1):
            km = seq[start:start + k]
            canon = get_canonical_form(km)
            if canon not in kmer_dict:
                kmer_dict[canon] = [start]
            else:
                kmer_dict[canon].append(start)
        return kmer_dict

    # first_kmer_dict = create_kmer_pos_dict(seq1, k)
    sec_kmer_dict = create_kmer_pos_dict(seq2, k)

    for i in range(len(seq1) - k + 1):
        key = get_canonical_form(seq1[i:i+k])
        if key in sec_kmer_dict:
            start2 = sec_kmer_dict[key]
            for pos2 in start2:
                out.add((i, pos2))
    return out


def shared_kmers_v7(k, fasta_path):
    seq1, seq2 = parse_fasta_two(fasta_path)
    out = set()

    _tbl = str.maketrans({'A':'T','T':'A','C':'G','G':'C'})
    def reverse_complement(s):
        return s.translate(_tbl)[::-1]

    def get_canonical_form(s):
        r = reverse_complement(s)
        return s if s <= r else r

    def create_kmer_pos_dict(seq, k):
        d, n = {}, len(seq)
        for i in range(n - k + 1):
            key = get_canonical_form(seq[i:i+k])
            d.setdefault(key, []).append(i)
        return d

    # first_kmer_dict = create_kmer_pos_dict(seq1, k)
    sec_kmer_dict = create_kmer_pos_dict(seq2, k)

    for i in range(len(seq1) - k + 1):
        key = get_canonical_form(seq1[i:i+k])
        if key in sec_kmer_dict:
            start2 = sec_kmer_dict[key]
            for pos2 in start2:
                out.add((i, pos2))
    return out


if __name__ == "__main__":
    # Select function
    shared_kmers = shared_kmers_v7
    # Pairs
    file_kmer_pair = [['data47.fna', 9], ['data48.fna', 17]]
    pair = 1
    target_file = file_kmer_pair[pair][0]
    k = file_kmer_pair[pair][1]

    start = time.time()
    out = shared_kmers(k, target_file)
    end = time.time()
    run_duration = end - start

    print(out)
    print('Runtime:', run_duration)

