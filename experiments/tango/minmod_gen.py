#!/usr/bin/env python3
"""Candidate generator for minmod.py: the original seed's code rebuilt from modules (David,
14 Dec 2026). Original: HEAD $BLUBO^B>C $=?> $$BLUBO %} OYHOB.

  front  orig   $BLUBO^B>C            (as the original)
         nob    $BLUBO>C              (^B dropped: with the ZERO start R is at 0 on any strand)
         two    $BLUBO^B>C^D$BLUBO>C  (also search the other strand when F is toggleable: F's
                                      position there is the original's end, W follows if it may)
         twob   $BLUBO>C^D$BLUBO>C
  rset   ''     or $Z>B before the front (empty search: F to 0 of its strand, R to F where allowed;
                                      for the plain start, R1)
  stop   ?LAB>  repeated k times; LAB's complement is the tag's last m symbols, so m copies follow
         (BLUBO 5, BLU 5 [OYH = the tag's first 3], LUBO 4, UBO 3)
  end    one    $$BLUBO =*m %        (the original's: F to I's strand, search its tag)
         one-   $BLUBO =*m %         (the first $ dropped: F is already on I's strand)
         both   ... =*m %^D%         (then cut the other strand too, if F is toggleable)
         both-
         bothS  $BLUBO^D$BLUBO =*m %^D%   (search the other strand's tag too, at the end)

    minmod_gen.py [FILTER...]   prints NAME=SEQ per candidate (FILTER: substrings of the name)
"""
import sys

HEAD = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE"
TAIL = "}OYHOB"
FRONT = {"orig": "$BLUBO^B>C", "nob": "$BLUBO>C", "two": "$BLUBO^B>C^D$BLUBO>C", "twob": "$BLUBO>C^D$BLUBO>C"}
RSET = {"": "", "z": "$Z>B"}
LABS = {"BLUBO": 5, "BLU": 5, "LUBO": 4, "UBO": 3}
END = {"one": ("$$BLUBO", "%"), "one-": ("$BLUBO", "%"), "both": ("$$BLUBO", "%^D%"),
       "both-": ("$BLUBO", "%^D%"), "bothS": ("$BLUBO^D$BLUBO", "%^D%")}


def candidates():
    for r, rs in RSET.items():
        for fr, f in FRONT.items():
            for lab, m in LABS.items():
                for k in range(1, 5):
                    for en, (e1, e2) in END.items():
                        name = f"{r or '-'}.{fr}.{lab}{k}.{en}"
                        yield name, HEAD + rs + f + "$=" + f"?{lab}>" * k + e1 + "=" * m + e2 + TAIL


if __name__ == "__main__":
    filt = sys.argv[1:]
    for n, s in candidates():
        if all(x in n for x in filt):
            print(f"{n}={s}")
