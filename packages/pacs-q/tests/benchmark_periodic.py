"""Time 100,000 vector images against the prior fractional-rounding kernel."""
from time import perf_counter
import numpy as np
from pacsq.periodic import minimum_image

for box in (np.diag([77.,80.,84.]), np.array([[77.,0,0],[23.,80.,0],[19.,27.,84.]])):
    rng=np.random.default_rng(41)
    x=rng.normal(size=(100_000,3))*40
    def old():
        f=x@np.linalg.inv(box)
        return (f-np.rint(f))@box
    old_value=old()
    new=minimum_image(x,box)
    for label, fun in (("round",old),("exact",lambda:minimum_image(x,box))):
        elapsed=[]
        for i in range(7):
            t=perf_counter()
            fun()
            elapsed.append(perf_counter()-t)
        print("orthogonal" if box[2,0]==0 else "triclinic",label,"median_ms",1000*np.median(elapsed))
    print("changed_image_count",int((np.linalg.norm(new-old_value,axis=1)>1e-7).sum()))
