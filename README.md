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
- The index stores positions for ordinary (noncanonical) k-mers. We don't yet store which strand a match came from.
- Reverse complementing a word at a time rather than a base at a time.


## K-mers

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

If the counts are 2, 0, 3 then the positions for the last k-mer start at offset 2, and stop before offset 5. We retain the offsets and use the counts as our current position in each bucket when filling them.

`gcc test.c -o test && ./test` checks packing across words, subsequences, and the index.
