from verifiers.dfthcsos.example_submission.sliding_angle_k_circuit import *
import sys
words=load_angle_words("submission/strategy-round/dfthcsos/c45-margin.npz")
for i,d in enumerate(batch_deltas(words,5)):
    if i not in (1,5,7,11): continue
    F,rows,D,rem=splitlow4(d);w=len(D);p=Echelon(rows).null(7*w)
    with open(f"{sys.argv[1]}/s{i}.txt","w") as f:
        print(w,len(p),file=f)
        for x in p: print(*[(x>>(w*q))&((1<<w)-1) for q in range(7)],file=f)
