import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import newmech as N
e=lambda s,t=.01,k=2:N.event(s,t,k)
assert e([.002,.015,.02,.018])==[0,1,1,False,.002,1]
assert e([0,.001,.013,.015])==[1,2,2,False,.001,1]
assert e([0,0,0,.02])[1:3]==[3,None] and e([0,0,0,.02])[5] is None
assert e([0,.02,0,.02])[3] and e([0,.02,0,0])[5]==0
assert N.merged("Iapapapa|pa+aa|pp2|togR|A|done")=="Iapa|pa+aa|pp2" and N.outcome("Ia|aa|pp1|tog-|A+frag+P|done")=="copy+fragment"
r=dict(products=[{"Iap|x|pp1|tog-|A|done":6,"Iap|x|pp1|togF|frag|done":2,"Ia|x|pp1|tog-|A|done":2},{"Ia|x|pp1|tog-|A|done":10}])
assert N.shares(r,N.merged,2)==[{"Iap|x|pp1":.4,"Ia|x|pp1":.6}] and N.shares(r,N.merged,1)[0]["Iap|x|pp1"]==.8
print("ok")
