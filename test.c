#define DNA_TEST
#include "dna.c"
#include <assert.h>

int main(){
    DNASeq* seq = seq_from_string("ACGTACGTACGTACGTACGTACGTACGTACGTACGT");
    assert(seq && seq->size_words == 2);
    DNASeq* sub = subseq(seq,31,4);
    char* str = seq_to_string(sub);
    assert(strcmp(str,"TACG") == 0);
    free(str); free_seq(sub);
    assert(subseq(seq,35,2) == NULL);
    DNASeq* rc = reverse_complement(seq);
    DNASeq* rr = reverse_complement(rc);
    for (size_t i=0; i<seq->length; i++){assert(get_base(seq,i) == get_base(rr,i));}
    KmerIndex* idx = index_kmers(seq,3);
    assert(idx->offsets[idx->buckets] == seq->length-2);
    for (size_t i=idx->offsets[6]; i<idx->offsets[7]; i++){
        assert(idx->positions[i]%4 == 0);
    }
    assert(idx->offsets[7]-idx->offsets[6] == 9);
    free_index(idx); free_seq(rr); free_seq(rc); free_seq(seq);
    return 0;
}
