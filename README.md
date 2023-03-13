# DNA Packing

I'd like to establish a representation of a DNA sequence such that we don't need an entire byte to represent each base. Beyond that, I'd like to be able to get counts of subsequences of length k (k-mers), which should be useful if we later try doing alignment or assembly.

## Using The Project

```
gcc -o dna dna.c
./dna
```

It builds a short sequence, prints its reverse complement, and counts canonical 3-mers.

## Making The Project

First, how do we represent a sequence? The obvious answer is a string:

```
char* seq = "ACGTTA";
```

Consider what we're actually storing in the above string. We have 4 possible values, which can be represented by 2 bits, but we're allocating 8 bits for each. If we were to store 3 billion bases, we'd need ~3GB for the chars alone, as opposed to ~750MB if we could use all the bits.

We'll use a word of 64 bits, with 32 bases stored in each word. The getter/setter can then calculate both the word we're operating on and our offset within that word. I chose the values of A, C, G, T (0, 1, 2, 3) such that XORing the low 2 bits with 3 gives us the complement. This is more useful than just saving space, as we'll get to later.

Beyond that, a k-mer of length k is 2k bits, so it already is a number. For small k we can skip hashing completely and use the k-mer as an index into an array of counters. Rolling the k-mer along the sequence (shift, OR in the new base, mask) means each position costs a handful of operations.

### What's not here yet

- `N` bases. Real data has them, and right now `seq_from_string` just refuses the input. A second bitmap marking unknown positions is probably the way to go.
- Positions. Counting is only half an index; with the counts as prefix sums we could store where each k-mer occurs.
- Reverse complementing a word at a time rather than a base at a time.
