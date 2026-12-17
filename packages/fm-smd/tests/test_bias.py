import numpy as np
from openmm import Context, Platform, System, VerletIntegrator, unit
from scipy.spatial.transform import Rotation
from fm_smd.bias import evaluate, guide_parameters, projection_force, set_projection, moving_langevin

def test_bias():
    rng=np.random.default_rng(4)
    x=np.array([[0.,0,0],[1.,0,0],[.2,1.5,.4],[.3,.7,1.2],[.4,.7,1.3],[.2,.5,1.1]])
    anchors=[[0],[1],[2]]
    ligand=[3,4,5]
    box=np.eye(3)*6
    values=guide_parameters(x,ligand,anchors,rng.normal(size=(3,3)))
    x+=rng.normal(scale=.025,size=x.shape)
    k=12*418.4
    center=.05
    s=System()
    for i in x:s.addParticle(12.)
    force=projection_force(anchors,ligand,box,12)
    s.addForce(force)
    it=VerletIntegrator(.002)
    ctx=Context(s,it,Platform.getPlatformByName('Reference'))
    set_projection(force,ctx,values)
    ctx.setParameter('smd_center',center)
    def e(y,with_forces=False):
        ctx.setPositions(y)
        z=ctx.getState(energy=True,forces=with_forces)
        return (z.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                z.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer) if with_forces else None)
    energy,F=e(x,True)
    expected=.5*k*(evaluate(x,ligand,anchors,values,box)-center)**2
    assert abs(energy-expected)<1e-9
    FD=np.empty_like(x)
    for i in range(len(x)):
        for j in range(3):
            d=np.zeros_like(x);d[i,j]=1e-6
            FD[i,j]=-(e(x+d)[0]-e(x-d)[0])/(2e-6)
    assert np.max(abs(F-FD))<1e-5, np.max(abs(F-FD))
    assert np.linalg.norm(F.sum(axis=0))<1e-9
    assert np.linalg.norm(np.cross(x,F).sum(axis=0))<1e-9
    rot=Rotation.from_rotvec([.42,-.63,.23]).as_matrix()
    y=x@rot
    periodic=x.copy()
    periodic[ligand]+=np.array([6.,-6.,0])
    for moved,expected_force in ((x+[1.,2.,3.],F),(y,F@rot),(periodic,F)):
        shifted_energy,shifted_force=e(moved,True)
        assert abs(energy-shifted_energy)<1e-9
        assert np.max(abs(shifted_force-expected_force))<1e-9
    print('Reference force max finite-difference error',np.max(abs(F-FD)),'kJ/mol/nm')
    del ctx
    it=moving_langevin(.002,300,2,.5,42)
    ctx=Context(s,it,Platform.getPlatformByName('Reference'))
    set_projection(force,ctx,values)
    ctx.setPositions(x)
    ctx.setVelocities(np.zeros_like(x))
    start=.5*k*evaluate(x,ligand,anchors,values,box)**2
    end=.5*k*(evaluate(x,ligand,anchors,values,box)-.0001)**2
    it.step(1)
    assert abs(ctx.getParameter('smd_center')-.0001)<1e-12
    assert abs(it.getGlobalVariableByName('pull_work')-(end-start))<1e-8
    saved=ctx.createCheckpoint()
    it.step(3)
    a=ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    ctx.loadCheckpoint(saved)
    it.step(3)
    b=ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    assert np.array_equal(a,b)
    print('Exact fixed-configuration work and stochastic checkpoint replay passed')

if __name__=='__main__':test_bias()
