#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define BITS_PW 64
#define BASES_PW 32

/*
Representation of a DNA sequence, to be used for counting k-mers.

    A base is one of four things (A, C, G, T), so it only needs 2 bits.
    A char per base wastes the other 6. Packing 32 bases into a 64 bit
    word gives us:

        base 3  base 2  base 1  base 0
         11      10      01      00        <- base 0 is the lowest 2 bits

    We pick the encoding such that complementing a base is a single
    operation. With A=0, C=1, G=2, T=3, the complement of a base is
    always 3 - base, which is the same as base XOR 3, ie:

        A (00) -> T (11)
        C (01) -> G (10)
        G (10) -> C (01)
        T (11) -> A (00)

    Notably this means reverse complementing a k-mer later on never
    needs a lookup table.
*/
typedef struct {
    uint64_t* words;
    size_t size_words;
    size_t length; // in bases, not words
} DNASeq;


DNASeq* allocate_seq(size_t length){
    DNASeq* seq = malloc(sizeof(DNASeq));
    if (seq == NULL){return NULL;}

    seq->size_words = length/BASES_PW + (length%BASES_PW != 0);
    // allocate an extra word if the length isn't divisible by BASES_PW

    seq->words = calloc(seq->size_words ? seq->size_words : 1, sizeof(uint64_t));
    if (seq->words == NULL){
        free(seq);
        return NULL;
    }

    seq->length = length;
    return seq;
}

int free_seq(DNASeq* seq){
    free(seq->words);
    free(seq);
    return 1;
}


// returns the 2 bit value of base i. No bounds checking, we assume the caller has it
uint8_t get_base(DNASeq* seq, size_t i){
    size_t shift = (i % BASES_PW) * 2;
    return (seq->words[i / BASES_PW] >> shift) & 3;
}

void set_base(DNASeq* seq, size_t i, uint8_t b){
    size_t shift = (i % BASES_PW) * 2;

    // clear BOTH bits before ORing in the new value, else we can't set a bit back to 0
    seq->words[i / BASES_PW] &= ~(3ULL << shift);
    seq->words[i / BASES_PW] |= ((uint64_t)(b & 3) << shift);
}


int base_from_char(char c){
    switch (c){
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
    }
    return -1; // notably this includes N, which real sequencer output has a lot of
}

DNASeq* seq_from_string(const char* str){
    size_t len = strlen(str);
    DNASeq* seq = allocate_seq(len);
    if (seq == NULL){return NULL;}

    for (size_t i = 0; i < len; i++){
        int b = base_from_char(str[i]);
        if (b < 0){
            free_seq(seq);
            return NULL;
        }
        set_base(seq, i, b);
    }

    // we could handle N with a second bitmap marking "unknown" positions,
    // then k-mers overlapping an unknown position get skipped.
    return seq;
}

// user needs to free the returned string
char* seq_to_string(DNASeq* seq){
    char* out = malloc(seq->length + 1);
    if (out == NULL){return NULL;}

    for (size_t i = 0; i < seq->length; i++){
        out[i] = "ACGT"[get_base(seq, i)];
    }
    out[seq->length] = '\0';

    return out;
}


/*
Reverse complement: read the opposite strand, 5' to 3'.

    Reverse the order, complement every base.

        ACGGT
        reversed:      TGGCA
        complemented:  ACCGT

    Doing this a base at a time is slow-ish. We could do it a word
    at a time (complement is just ~word, and reversing 2-bit groups is
    a few swaps of shrinking size) but for now the simple version is
    easier to check by eye.
*/
DNASeq* reverse_complement(DNASeq* seq){
    DNASeq* ret = allocate_seq(seq->length);
    if (ret == NULL){return NULL;}

    for (size_t i = 0; i < seq->length; i++){
        set_base(ret, i, get_base(seq, seq->length - 1 - i) ^ 3);
    }

    return ret;
}


void kmer_to_string(uint64_t kmer, int k, char* out){
    // first base of the k-mer sits in the highest bits, since new bases shift in from the right
    for (int i = 0; i < k; i++){
        out[i] = "ACGT"[(kmer >> (2 * (k - 1 - i))) & 3];
    }
    out[k] = '\0';
}

/*
Counts every k-mer in a sequence, using the k-mer itself as an index.

    k bases is 2k bits, so a k-mer IS a number between 0 and 4^k - 1.
    That means our "hash table" is just an array of 4^k counters, with
    no hashing and no collisions. The cost is memory, which is why we
    cap k (4^12 counters is already 64MB).

    We don't want to rebuild each k-mer from scratch at every position,
    so we roll it. Shift left 2, bring in the new base, mask off the base
    that fell out the top. With k=3, a window of C T A sliding onto a G:

        fwd before:    01 11 00        (C T A)
        shift left 2:  01 11 00 00
        OR new G:      01 11 00 10
        mask to 6 bits (2k) drops the C, leaving  11 00 10  (T A G)

    The reverse complement of the window rolls too, just in the other
    direction. Its first base is the complement of our newest base, so
    the new base goes in at the TOP and everything else slides down.

    If canonical is set, we count min(fwd, rev) so a k-mer and its
    reverse complement are the same entry. Sequencing doesn't tell us
    which strand we read, so this is usually what we want.
*/
uint32_t* count_kmers(DNASeq* seq, int k, int canonical){
    if (k < 1 || k > 12){return NULL;}

    size_t table_size = 1ULL << (2 * k);
    uint32_t* counts = calloc(table_size, sizeof(uint32_t));
    if (counts == NULL){return NULL;}

    uint64_t mask = table_size - 1;
    uint64_t fwd = 0;
    uint64_t rev = 0;

    for (size_t i = 0; i < seq->length; i++){
        uint64_t b = get_base(seq, i);

        fwd = ((fwd << 2) | b) & mask;
        rev = (rev >> 2) | ((3ULL ^ b) << (2 * (k - 1)));

        if (i + 1 < (size_t)k){continue;} // window isn't full yet

        uint64_t idx = (canonical && rev < fwd) ? rev : fwd;
        counts[idx]++;
    }

    // could store positions too, using these counts as prefix sums to
    // work out where each k-mer's bucket starts (counting sort style).
    // That would give us a real index for seed-and-extend alignment.
    return counts;
}


/*
    Rather than allocating 4^k lists of positions, we can store all the
    positions in one array. If our counts for 3 buckets are 2,0,3 then
    our offsets are 0,2,2,5. Positions for bucket i are in the range
    [offsets[i], offsets[i+1]). The extra offset is the length of the list.
*/
typedef struct {
    size_t* offsets;
    size_t* positions;
    size_t buckets;
} KmerIndex;

KmerIndex* index_kmers(DNASeq* seq, int k){
    if (k < 1 || k > 10 || seq->length > UINT32_MAX){return NULL;}
    uint32_t* counts = count_kmers(seq,k,0);
    if (!counts){return NULL;}
    KmerIndex* idx = malloc(sizeof(KmerIndex));
    if (!idx){free(counts); return NULL;}
    idx->buckets = (size_t)1 << (2*k);
    idx->offsets = calloc(idx->buckets+1,sizeof(size_t));
    size_t n = seq->length >= (size_t)k ? seq->length-k+1 : 0;
    idx->positions = n <= SIZE_MAX/sizeof(size_t) ? calloc(n?n:1,sizeof(size_t)) : NULL;
    if (!idx->offsets || !idx->positions){
        free(counts); free(idx->offsets); free(idx->positions); free(idx); return NULL;
    }
    for (size_t i=0; i<idx->buckets; i++){
        idx->offsets[i+1] = idx->offsets[i]+counts[i];
        counts[i] = 0; // use the counts now as offsets relative to a bucket
    }
    uint64_t val = 0;
    for (size_t i=0; i<seq->length; i++){
        val = ((val<<2)|get_base(seq,i)) & (idx->buckets-1);
        if (i+1 < (size_t)k){continue;}
        idx->positions[idx->offsets[val]+counts[val]++] = i+1-k;
    }
    free(counts);
    return idx;
}

void free_index(KmerIndex* idx){
    free(idx->positions); free(idx->offsets); free(idx);
}

DNASeq* subseq(DNASeq* seq, size_t start, size_t len){
    if (start > seq->length || len > seq->length-start){return NULL;}
    DNASeq* ret = allocate_seq(len);
    if (!ret){return NULL;}
    for (size_t i=0; i<len; i++){set_base(ret,i,get_base(seq,start+i));}
    return ret;
}

int main(){
    const char* input = "ACGTACGTTAGCTAGCTAGGATCCATTACGGT";
    DNASeq* seq = seq_from_string(input);
    if (seq == NULL){
        printf("couldn't build sequence\n");
        return 1;
    }

    char* str = seq_to_string(seq);
    printf("seq:   %s\n", str);
    printf("words: %zu for %zu bases\n", seq->size_words, seq->length);

    DNASeq* rc = reverse_complement(seq);
    char* rc_str = seq_to_string(rc);
    printf("rc:    %s\n", rc_str);

    // reverse complement twice should give us the original back
    DNASeq* rcrc = reverse_complement(rc);
    char* rcrc_str = seq_to_string(rcrc);
    printf("rc(rc) matches original: %s\n", strcmp(str, rcrc_str) == 0 ? "yes" : "NO");

    int k = 3;
    uint32_t* counts = count_kmers(seq, k, 1);
    char name[16];

    printf("\ncanonical %d-mers:\n", k);
    for (size_t i = 0; i < (1ULL << (2*k)); i++){
        if (counts[i] == 0){continue;}
        kmer_to_string(i, k, name);
        printf("%s %u\n", name, counts[i]);
    }

    KmerIndex* idx = index_kmers(seq,3);
    if (idx){
        // ACG = 00 01 10 = 6
        printf("ACG at:");
        for (size_t i=idx->offsets[6]; i<idx->offsets[7]; i++){
            printf(" %zu",idx->positions[i]);
        }
        printf("\n");
        free_index(idx);
    }
    free(counts);
    free(str); free(rc_str); free(rcrc_str);
    free_seq(seq); free_seq(rc); free_seq(rcrc);
    return 0;
}
