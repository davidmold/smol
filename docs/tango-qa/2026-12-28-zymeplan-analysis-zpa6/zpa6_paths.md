# ZPA Step 6: textual SStr paths of all SStr diagram cases (exploratory)

## copyoff(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1),(B1)
(A1,B1_1),(B1)
(A1),(B1),(B1_1)
  overall: (A1).>(B1) -> [(A1),(B1)] + (B1_1)
```
Alternative 2:
```
(G),(S)
(G,S_1),(S)
(G),(S),(S_1)
  overall: (G).>(S) -> [(G),(S)] + (S_1)
```

## copyoffpart(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1),(B1,B2,B3)
(A1,B2_1),(B1,B2,B3)
(A1),(B1,B2,B3),(B2_1)
  overall: (A1).>(B1,B2,B3) -> [(A1),(B1,B2,B3)] + (B2_1)
```
Alternative 2:
```
(G),(S,T,U)
(G,T_1),(S,T,U)
(G),(S,T,U),(T_1)
  overall: (G).>(S,T,U) -> [(G),(S,T,U)] + (T_1)
```

## graft(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1),(B1,B2)
(A1,B1_1,B2_1),(B1,B2)
(A1,B1_1),(B1,B2),(B2_1)
  overall: (A1).>(B1,B2) -> [(A1,B1_1),(B1,B2)] + (B2_1)
```
Alternative 2:
```
(G),(S,T)
(G,S_1,T_1),(S,T)
(G,S_1),(S,T),(T_1)
  overall: (G).>(S,T) -> [(G,S_1),(S,T)] + (T_1)
```

## spit2(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1,A2,A3),(B1,B2)
(A1,A2,A3,B1_1),(B1,B2)
(A1,A2,A3,B1_1,A2_1),(B1,B2)
(A1,A2,A3),(B1,B2),(B1_1,A2_1)
  overall: (A1,A2,A3).>(B1,B2) -> [(A1,A2,A3),(B1,B2)] + (B1_1,A2_1)
```
Alternative 2:
```
(G,H,J),(S,T)
(G,H,J,S_1),(S,T)
(G,H,J,S_1,H_1),(S,T)
(G,H,J),(S,T),(S_1,H_1)
  overall: (G,H,J).>(S,T) -> [(G,H,J),(S,T)] + (S_1,H_1)
```

## shedover(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1,A2,A3),(B1)
(A1,B1_1,A3),(B1)
(A1),(B1),(B1_1,A3)
  overall: (A1,A2,A3).>(B1) -> [(A1),(B1)] + (B1_1,A3)
```
Alternative 2:
```
(G,H,J),(S)
(G,S_1,J),(S)
(G),(S),(S_1,J)
  overall: (G,H,J).>(S) -> [(G),(S)] + (S_1,J)
```

## shedover(A, B)  (ZPA4 SStr; key shedover-alt)

Alternative 1:
```
(A1,A2,A3),(B1)
(A1,B1_1,A3),(B1)
(A1,B1_1),(B1),(A3)
  overall: (A1,A2,A3).>(B1) -> [(A1,B1_1),(B1)] + (A3)
```
Alternative 2:
```
(G,H,J),(S)
(G,S_1,J),(S)
(G,S_1),(S),(J)
  overall: (G,H,J).>(S) -> [(G,S_1),(S)] + (J)
```

## pinch(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1,A2),(B1,B2,B3)
(A1,A2,B1_1),(B1,B2,B3)
(A1),(B1,B2,B3),(A2,B1_1)
(A1,B2_1),(B1,B2,B3),(A2,B1_1)
  overall: (A1,A2).>(B1,B2,B3) -> [(A1,B2_1),(B1,B2,B3)] + (A2,B1_1)
```
Alternative 2:
```
(G,H),(S,T,U)
(G,H,S_1),(S,T,U)
(G),(S,T,U),(H,S_1)
(G,T_1),(S,T,U),(H,S_1)
  overall: (G,H).>(S,T,U) -> [(G,T_1),(S,T,U)] + (H,S_1)
```

## donateshed(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1,A2),(B1)
(A1,A2),(B1,A1_1,A2_1)
(A1),(B1,A1_1,A2_1),(A2)
  overall: (A1,A2).>(B1) -> [(A1),(B1,A1_1,A2_1)] + (A2)
```
Alternative 2:
```
(G,H),(S)
(G,H),(S,G_1,H_1)
(G),(S,G_1,H_1),(H)
  overall: (G,H).>(S) -> [(G),(S,G_1,H_1)] + (H)
```

## regrow-over-onto(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1,A2,A3),(B1,B2)
(A1,A2,B1_1),(B1,B2)
(A1,A2,B1_1),(B1,B2,A2_1,B1_2)
(A1,A2,B1_1),(B1,B2),(A2_1,B1_2)
  overall: (A1,A2,A3).>(B1,B2) -> [(A1,A2,B1_1),(B1,B2)] + (A2_1,B1_2)
```
Alternative 2:
```
(G,H,J),(S,T)
(G,H,S_1),(S,T)
(G,H,S_1),(S,T,H_1,S_2)
(G,H,S_1),(S,T),(H_1,S_2)
  overall: (G,H,J).>(S,T) -> [(G,H,S_1),(S,T)] + (H_1,S_2)
```

## regrow-all(A, B)  (ZPA4 SStr)

Alternative 1:
```
(A1,A2),(B1,B2)
(A1,B1_1),(B1,B2)
(A1,B1_1),(B1,B2,A1_1,B1_2)
(A1,B1_1),(),(B1,B2,A1_1,B1_2)
  overall: (A1,A2).>(B1,B2) -> [(A1,B1_1),()] + (B1,B2,A1_1,B1_2)
```
Alternative 2:
```
(G,H),(S,T)
(G,S_1),(S,T)
(G,S_1),(S,T,G_1,S_2)
(G,S_1),(),(S,T,G_1,S_2)
  overall: (G,H).>(S,T) -> [(G,S_1),()] + (S,T,G_1,S_2)
```

## releaseall(A, B)  (ZPA5 SStr; key releaseall-A)

Alternative 1:
```
(A1),(B1)
(),(B1),(A1)
  overall: (A1).>(B1) -> [(),(B1)] + (A1)
```
Alternative 2:
```
(G),(S)
(),(S),(G)
  overall: (G).>(S) -> [(),(S)] + (G)
```

## releaseall(B, A)  (ZPA5 SStr; key releaseall-B)

Alternative 1:
```
(A1),(B1)
(A1),(),(B1)
  overall: (A1).>(B1) -> [(A1),()] + (B1)
```
Alternative 2:
```
(G),(S)
(G),(),(S)
  overall: (G).>(S) -> [(G),()] + (S)
```

## release(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1,A2),(B1)
(A1),(B1),(A2)
  overall: (A1,A2).>(B1) -> [(A1),(B1)] + (A2)
```
Alternative 2:
```
(G,H),(S)
(G),(S),(H)
  overall: (G,H).>(S) -> [(G),(S)] + (H)
```

## copyoff(B, A)  (ZPA5 SStr; key copyoff-BA)

Alternative 1:
```
(A1),(B1)
(A1),(B1,A1_1)
(A1),(B1),(A1_1)
  overall: (A1).>(B1) -> [(A1),(B1)] + (A1_1)
```
Alternative 2:
```
(G),(S)
(G),(S,G_1)
(G),(S),(G_1)
  overall: (G).>(S) -> [(G),(S)] + (G_1)
```

## retail(B, A)  (ZPA5 SStr; key retail-BA)

Alternative 1:
```
(A1,A2),(B1)
(A1),(B1),(A2)
(A1,B1_1),(B1),(A2)
  overall: (A1,A2).>(B1) -> [(A1,B1_1),(B1)] + (A2)
```
Alternative 2:
```
(G,H),(S)
(G),(S),(H)
(G,S_1),(S),(H)
  overall: (G,H).>(S) -> [(G,S_1),(S)] + (H)
```

## regrow-over-onto(A, B)  (ZPA5 SStr; key regrow-over-onto-Z0)

Alternative 1:
```
(A1,A2),(B1,B2)
(A1,B1_1),(B1,B2)
(A1,B1_1),(B1,B2,A1_1,B1_2)
(A1,B1_1),(B1,B2),(A1_1,B1_2)
  overall: (A1,A2).>(B1,B2) -> [(A1,B1_1),(B1,B2)] + (A1_1,B1_2)
```
Alternative 2:
```
(G,H),(S,T)
(G,S_1),(S,T)
(G,S_1),(S,T,G_1,S_2)
(G,S_1),(S,T),(G_1,S_2)
  overall: (G,H).>(S,T) -> [(G,S_1),(S,T)] + (G_1,S_2)
```

## autocopyoff(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1),(B1)
(A1,A1_1),(B1)
(A1),(B1),(A1_1)
  overall: (A1).>(B1) -> [(A1),(B1)] + (A1_1)
```
Alternative 2:
```
(G),(S)
(G,G_1),(S)
(G),(S),(G_1)
  overall: (G).>(S) -> [(G),(S)] + (G_1)
```

## autocopyoff-run(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1,A2),(B1)
(A1,A2,A1_1,A2_1),(B1)
(A1,A2,A1_1,A2_1,A1_2),(B1)
(A1,A2),(B1),(A1_1,A2_1,A1_2)
  overall: (A1,A2).>(B1) -> [(A1,A2),(B1)] + (A1_1,A2_1,A1_2)
```
Alternative 2:
```
(G,H),(S)
(G,H,G_1,H_1),(S)
(G,H,G_1,H_1,G_2),(S)
(G,H),(S),(G_1,H_1,G_2)
  overall: (G,H).>(S) -> [(G,H),(S)] + (G_1,H_1,G_2)
```
Action path (continuing copies as one row), alternative 2:
```
(G,H),(S)
(G,H,G_1,H_1,G_2),(S)
(G,H),(S),(G_1,H_1,G_2)
```

## autocopyoff-over(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1,A2,A3),(B1)
(A1,A2,A1_1,A2_1),(B1)
(A1,A2,A1_1,A2_1,A1_2),(B1)
(A1,A2),(B1),(A1_1,A2_1,A1_2)
  overall: (A1,A2,A3).>(B1) -> [(A1,A2),(B1)] + (A1_1,A2_1,A1_2)
```
Alternative 2:
```
(G,H,J),(S)
(G,H,G_1,H_1),(S)
(G,H,G_1,H_1,G_2),(S)
(G,H),(S),(G_1,H_1,G_2)
  overall: (G,H,J).>(S) -> [(G,H),(S)] + (G_1,H_1,G_2)
```
Action path (continuing copies as one row), alternative 2:
```
(G,H,J),(S)
(G,H,G_1,H_1,G_2),(S)
(G,H),(S),(G_1,H_1,G_2)
```

## autocopyoffpart(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1,A2,A3),(B1)
(A1,A2,A3,A2_1),(B1)
(A1,A2,A3),(B1),(A2_1)
  overall: (A1,A2,A3).>(B1) -> [(A1,A2,A3),(B1)] + (A2_1)
```
Alternative 2:
```
(G,H,J),(S)
(G,H,J,H_1),(S)
(G,H,J),(S),(H_1)
  overall: (G,H,J).>(S) -> [(G,H,J),(S)] + (H_1)
```

## autocopyoff-shed(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1,A2),(B1)
(A1,A2,A1_1,A2_1),(B1)
(A1),(B1),(A2,A1_1,A2_1)
  overall: (A1,A2).>(B1) -> [(A1),(B1)] + (A2,A1_1,A2_1)
```
Alternative 2:
```
(G,H),(S)
(G,H,G_1,H_1),(S)
(G),(S),(H,G_1,H_1)
  overall: (G,H).>(S) -> [(G),(S)] + (H,G_1,H_1)
```

## shed-regrow(A, B)  (ZPA5 SStr)

Alternative 1:
```
(A1,A2),(B1)
(A1),(B1),(A2)
(A1,A1_1),(B1),(A2)
  overall: (A1,A2).>(B1) -> [(A1,A1_1),(B1)] + (A2)
```
Alternative 2:
```
(G,H),(S)
(G),(S),(H)
(G,G_1),(S),(H)
  overall: (G,H).>(S) -> [(G,G_1),(S)] + (H)
```

## shed(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1,A2),(B1)
(A1,A2,B1_1),(B1)
(A1),(B1),(A2,B1_1)
  overall: (A1,A2).>(B1) -> [(A1),(B1)] + (A2,B1_1)
```
Alternative 2:
```
(G,H),(S)
(G,H,S_1),(S)
(G),(S),(H,S_1)
  overall: (G,H).>(S) -> [(G),(S)] + (H,S_1)
```

## shedpart(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1,A2),(B1,B2)
(A1,A2,B2_1),(B1,B2)
(A1),(B1,B2),(A2,B2_1)
  overall: (A1,A2).>(B1,B2) -> [(A1),(B1,B2)] + (A2,B2_1)
```
Alternative 2:
```
(G,H),(S,T)
(G,H,T_1),(S,T)
(G),(S,T),(H,T_1)
  overall: (G,H).>(S,T) -> [(G),(S,T)] + (H,T_1)
```

## shedall(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1),(B1)
(A1,B1_1),(B1)
(),(B1),(A1,B1_1)
  overall: (A1).>(B1) -> [(),(B1)] + (A1,B1_1)
```
Alternative 2:
```
(G),(S)
(G,S_1),(S)
(),(S),(G,S_1)
  overall: (G).>(S) -> [(),(S)] + (G,S_1)
```

## retail(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1),(B1,B2)
(A1),(B1),(B2)
(A1),(B1,A1_1),(B2)
  overall: (A1).>(B1,B2) -> [(A1),(B1,A1_1)] + (B2)
```
Alternative 2:
```
(G),(S,T)
(G),(S),(T)
(G),(S,G_1),(T)
  overall: (G).>(S,T) -> [(G),(S,G_1)] + (T)
```

## retailpart(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1,A2),(B1,B2)
(A1,A2),(B1),(B2)
(A1,A2),(B1,A2_1),(B2)
  overall: (A1,A2).>(B1,B2) -> [(A1,A2),(B1,A2_1)] + (B2)
```
Alternative 2:
```
(G,H),(S,T)
(G,H),(S),(T)
(G,H),(S,H_1),(T)
  overall: (G,H).>(S,T) -> [(G,H),(S,H_1)] + (T)
```

## retail2(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1),(B1,B2)
(A1),(B1),(B2)
(A1),(B1,A1_1),(B2)
(A1),(B1),(B2),(A1_1)
  overall: (A1).>(B1,B2) -> [(A1),(B1)] + (B2) + (A1_1)
```
Alternative 2:
```
(G),(S,T)
(G),(S),(T)
(G),(S,G_1),(T)
(G),(S),(T),(G_1)
  overall: (G).>(S,T) -> [(G),(S)] + (T) + (G_1)
```

## retailpart2(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1,A2),(B1,B2,B3)
(A1,A2),(B1,B2),(B3)
(A1,A2),(B1,B2,A2_1),(B3)
(A1,A2),(B1),(B3),(B2,A2_1)
  overall: (A1,A2).>(B1,B2,B3) -> [(A1,A2),(B1)] + (B3) + (B2,A2_1)
```
Alternative 2:
```
(G,H),(S,T,U)
(G,H),(S,T),(U)
(G,H),(S,T,H_1),(U)
(G,H),(S),(U),(T,H_1)
  overall: (G,H).>(S,T,U) -> [(G,H),(S)] + (U) + (T,H_1)
```

## regrow(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1),(B1,B2,B3)
(A1,B1_1),(B1,B2,B3)
(A1,B1_1),(B1,B2,A1_1,B1_2)
(A1,B1_1),(B1,B2),(A1_1,B1_2)
  overall: (A1).>(B1,B2,B3) -> [(A1,B1_1),(B1,B2)] + (A1_1,B1_2)
```
Alternative 2:
```
(G),(S,T,U)
(G,S_1),(S,T,U)
(G,S_1),(S,T,G_1,S_2)
(G,S_1),(S,T),(G_1,S_2)
  overall: (G).>(S,T,U) -> [(G,S_1),(S,T)] + (G_1,S_2)
```

## regrow-onto(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1),(B1,B2)
(A1,B1_1),(B1,B2)
(A1,B1_1),(B1,B2,A1_1,B1_2)
(A1,B1_1),(B1,B2),(A1_1,B1_2)
  overall: (A1).>(B1,B2) -> [(A1,B1_1),(B1,B2)] + (A1_1,B1_2)
```
Alternative 2:
```
(G),(S,T)
(G,S_1),(S,T)
(G,S_1),(S,T,G_1,S_2)
(G,S_1),(S,T),(G_1,S_2)
  overall: (G).>(S,T) -> [(G,S_1),(S,T)] + (G_1,S_2)
```

## regrow-from(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1,A2),(B1,B2,B3)
(A1,A2,B1_1),(B1,B2,B3)
(A1,A2,B1_1),(B1,B2,A2_1,B1_2)
(A1,A2,B1_1),(B1,B2),(A2_1,B1_2)
  overall: (A1,A2).>(B1,B2,B3) -> [(A1,A2,B1_1),(B1,B2)] + (A2_1,B1_2)
```
Alternative 2:
```
(G,H),(S,T,U)
(G,H,S_1),(S,T,U)
(G,H,S_1),(S,T,H_1,S_2)
(G,H,S_1),(S,T),(H_1,S_2)
  overall: (G,H).>(S,T,U) -> [(G,H,S_1),(S,T)] + (H_1,S_2)
```

## regrow-over(A, B)  (ZPA1 (new SStr))

Alternative 1:
```
(A1,A2,A3),(B1,B2,B3)
(A1,A2,B1_1),(B1,B2,B3)
(A1,A2,B1_1),(B1,B2,A2_1,B1_2)
(A1,A2,B1_1),(B1,B2),(A2_1,B1_2)
  overall: (A1,A2,A3).>(B1,B2,B3) -> [(A1,A2,B1_1),(B1,B2)] + (A2_1,B1_2)
```
Alternative 2:
```
(G,H,J),(S,T,U)
(G,H,S_1),(S,T,U)
(G,H,S_1),(S,T,H_1,S_2)
(G,H,S_1),(S,T),(H_1,S_2)
  overall: (G,H,J).>(S,T,U) -> [(G,H,S_1),(S,T)] + (H_1,S_2)
```

