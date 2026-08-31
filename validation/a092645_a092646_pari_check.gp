\\ Independent post-result validator for OEIS A092645 and A092646.
\\
\\ Scope: the complete first n=13 production unit
\\   [10^12, 1.01 * 10^12).
\\
\\ Independence axes:
\\   - PARI/GP nextprime()/precprime() instead of libprimesieve;
\\   - maximal-run state machine instead of a six-prime sliding window;
\\   - 20 validation blocks of width 5 * 10^8 instead of the production
\\     unit decomposition.
\\
\\ Canonical invocation from the repository root:
\\   gp -q -f validation/a092645_a092646_pari_check.gp

count_slice(L, R) =
{
  my(p, residue, last_residue = 0, run_length = 0, last_prime = 0);
  my(count_645 = 0, count_646 = 0, anchors = 0, first_prime);

  if (L >= R, error("invalid half-open interval"));

  \\ Four primes strictly below L provide the complete left context.
  p = precprime(L - 1);
  for (i = 1, 3, p = precprime(p - 1));
  first_prime = p;

  while (1,
    residue = p % 4;
    if (residue == last_residue,
      run_length++,
      \\ A residue change closes the preceding maximal run.  Its final
      \\ prime is the anchor used by the production definition.
      if (last_residue == 1 && run_length == 4 &&
          last_prime >= L && last_prime < R,
        count_645++
      );
      if (last_residue == 3 && run_length == 4 &&
          last_prime >= L && last_prime < R,
        count_646++
      );
      last_residue = residue;
      run_length = 1
    );

    if (p >= L && p < R, anchors++);
    last_prime = p;

    \\ Processing the first prime at or above R supplies right closure.
    if (p >= R, break);
    p = nextprime(p + 1)
  );

  [count_645, count_646, anchors, first_prime, last_prime]
};

{
  if (version() != [2, 15, 4],
    error("this frozen validator requires PARI/GP 2.15.4")
  );

  \\ Fast cross-mode regression.  The expected values were independently
  \\ reproduced with a primesieve-12.0 textual stream and mawk-1.3.4 matcher.
  pilot_L = 1000000000000;
  pilot_R = 1000100000000;
  pilot = count_slice(pilot_L, pilot_R);
  if (pilot[1] != 52123 || pilot[2] != 52349 || pilot[3] != 3618282,
    error("pilot oracle mismatch")
  );

  pilot_left = count_slice(pilot_L, pilot_L + 50000000);
  pilot_right = count_slice(pilot_L + 50000000, pilot_R);
  if (pilot_left[1] + pilot_right[1] != pilot[1] ||
      pilot_left[2] + pilot_right[2] != pilot[2] ||
      pilot_left[3] + pilot_right[3] != pilot[3],
    error("pilot partition mismatch")
  );
  print("PILOT PASS range=", pilot_L, " ", pilot_R,
        " anchors=", pilot[3],
        " delta645=", pilot[1],
        " delta646=", pilot[2]);

  target_L = 1000000000000;
  target_R = 1010000000000;
  block_width = 500000000;
  block_total = 20;
  total_645 = 0;
  total_646 = 0;
  total_anchors = 0;
  first_prime = 0;
  last_prime = 0;

  for (block = 0, block_total - 1,
    block_L = target_L + block * block_width;
    block_R = block_L + block_width;
    result = count_slice(block_L, block_R);
    if (block == 0, first_prime = result[4]);
    last_prime = result[5];
    total_645 += result[1];
    total_646 += result[2];
    total_anchors += result[3];
    print("BLOCK PASS id=", block,
          " range=", block_L, " ", block_R,
          " anchors=", result[3],
          " delta645=", result[1],
          " delta646=", result[2])
  );

  \\ Frozen production-manifest row n13_g00/unit 0.
  if (total_645 != 5204163, error("A092645 unit total mismatch"));
  if (total_646 != 5204101, error("A092646 unit total mismatch"));
  if (total_anchors != 361840208, error("anchor total mismatch"));
  if (first_prime != 999999999937, error("left halo mismatch"));
  if (last_prime != 1010000000011, error("right closure mismatch"));
  if (total_anchors + 5 != 361840213,
    error("prime/anchor halo invariant mismatch")
  );

  print("INDEPENDENT N13 CHECK PASS range=", target_L, " ", target_R,
        " blocks=", block_total,
        " anchors=", total_anchors,
        " primes=", total_anchors + 5,
        " delta645=", total_645,
        " delta646=", total_646,
        " first_prime=", first_prime,
        " last_prime=", last_prime)
}
quit;
