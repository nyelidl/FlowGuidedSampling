"""Differentiable co-moving projection and a stepwise-exact moving spring."""
import numpy as np
from openmm import CustomCentroidBondForce, CustomCVForce, CustomIntegrator, unit

KCAL_A2_TO_KJ_NM2 = 418.4
FORCE_GROUP = 31

def orthorhombic(box):
    lengths = np.diag(box)
    if np.any(lengths <= 0) or not np.allclose(box, np.diag(lengths), atol=1e-7, rtol=0):
        raise ValueError('FM-SMD CV requires the frozen orthorhombic solvent box')
    return lengths

def local_frame(positions, anchors):
    o, a, b = (positions[g].mean(axis=0) for g in anchors)
    e1 = a - o
    ex = np.linalg.norm(e1)
    if ex < .15:
        raise ValueError('Degenerate first protein-frame axis')
    e1 /= ex
    e3 = np.cross(e1, b - o)
    ez = np.linalg.norm(e3)
    if ez < .15:
        raise ValueError('Degenerate second protein-frame axis')
    e3 /= ez
    return o, np.array([e1, np.cross(e3,e1), e3]).T

def anchor_groups(backbone, xyz):
    """Pick three nonoverlapping C-alpha patches with widely separated centroids."""
    indices = np.asarray(backbone)
    x = np.asarray(xyz)[indices]
    d = np.linalg.norm(x[:,None]-x[None],axis=2)
    p, q = np.unravel_index(d.argmax(),d.shape)
    axis = x[q]-x[p]
    height = np.linalg.norm(np.cross(x-x[p],axis),axis=1)/np.linalg.norm(axis)
    r = int(height.argmax())
    groups=[]
    for center in (p,q,r):
        mask = ~np.isin(indices, np.concatenate(groups) if groups else [])
        groups.append(indices[np.flatnonzero(mask)[np.argsort(d[center,mask])[:8]]])
    local_frame(xyz,groups)
    return groups

def guide_parameters(xyz, ligand, anchors, velocity):
    origin, basis = local_frame(xyz,anchors)
    q = (xyz[ligand]-origin) @ basis
    norm = np.linalg.norm(velocity)
    weights = (velocity @ basis) / (np.sqrt(len(ligand))*norm) if norm else np.zeros_like(q)
    return np.hstack((q,weights))

def evaluate(positions, ligand, anchors, values, box):
    origin,basis=local_frame(positions,anchors)
    q,w=np.split(values,2,axis=1)
    delta=positions[ligand]-origin-q@basis.T
    L=orthorhombic(box)
    delta-=np.floor(delta/L+.5)*L
    return float(np.sum((delta@basis)*w))

def projection_force(anchors, ligand, box, k_kcal_a2):
    """OpenMM energy in kJ/mol and coordinates in nm.
    
    Reconstruct the ligand image around the transported interval reference.
    Backbone groups are in the same bonded protein chain and share its image.
    Analytic differentiation includes the protein-frame reaction forces.
    """
    widths = orthorhombic(box)
    names = ('x','y','z')
    defs = []
    for a,L in zip(names,widths):
        defs.append(f'd{a}=dr{a}-{L:.16g}*floor(dr{a}/{L:.16g}+0.5)')
        defs.append(f'dr{a}={a}4-{a}1-qa*e1{a}-qb*e2{a}-qc*e3{a}')

    for a in names:
        defs.append(f'e2{a}=e3{names[(names.index(a)+1)%3]}*e1{names[(names.index(a)+2)%3]}-e3{names[(names.index(a)+2)%3]}*e1{names[(names.index(a)+1)%3]}')
    defs.extend(f'e3{a}=v{a}/vnorm' for a in names)
    defs.append('vnorm=sqrt(vx*vx+vy*vy+vz*vz)')
    defs.extend(f'v{a}=e1{b}*h{c}-e1{c}*h{b}' for a,b,c in ('xyz','yzx','zxy'))
    defs.extend(f'h{a}={a}3-{a}1' for a in names)
    defs.extend(f'e1{a}=l{a}/lnorm' for a in names)
    defs.append('lnorm=sqrt(lx*lx+ly*ly+lz*lz)')
    defs.extend(f'l{a}={a}2-{a}1' for a in names)
    score = '+'.join(f'd{a}*(wa*e1{a}+wb*e2{a}+wc*e3{a})' for a in names)
    inner=CustomCentroidBondForce(4,';'.join([score,*defs]))
    force=CustomCVForce('0.5*smd_k*(s-smd_center)^2')
    force.addGlobalParameter('smd_center',0.)
    force.addGlobalParameter('smd_k',k_kcal_a2*KCAL_A2_TO_KJ_NM2)
    force.addEnergyParameterDerivative('smd_center')
    for name in ('qa','qb','qc','wa','wb','wc'):
        inner.addPerBondParameter(name)
    for group in [*anchors,*[[i] for i in ligand]]:
        inner.addGroup([int(i) for i in group],[1.]*len(group))
    for i in range(len(ligand)):
        inner.addBond([0,1,2,i+3],[0.]*6)
    force.addCollectiveVariable('s',inner)
    force.setForceGroup(FORCE_GROUP)
    return force

def set_projection(force,context,values):
    inner_context=force.getInnerContext(context)
    inner=inner_context.getSystem().getForce(0)
    for i,row in enumerate(values):
        groups,_=inner.getBondParameters(i)
        inner.setBondParameters(i,groups,row.tolist())
    inner.updateParametersInContext(inner_context)

def moving_langevin(dt_ps, temp, friction, speed_A_ps, seed):
    """OpenMM's documented constrained Langevin-middle splitting.

    Shift the spring minimum once per 2 fs integration step at fixed coordinates.
    The quadratic increment yields exact discrete protocol work for that shift.
    Integrator, solvent velocities and thermostat RNG persist between FM updates.
    """
    it=CustomIntegrator(dt_ps)
    decay=np.exp(-friction*dt_ps)
    it.addGlobalVariable('a',decay)
    it.addGlobalVariable('b',np.sqrt(1-decay**2))
    it.addGlobalVariable('kT',(unit.MOLAR_GAS_CONSTANT_R*temp*unit.kelvin).value_in_unit(unit.kilojoule_per_mole))
    it.addGlobalVariable('smd_delta',speed_A_ps*.1*dt_ps)
    it.addGlobalVariable('pull_work',0.)
    it.addPerDofVariable('x1',0.)
    it.addUpdateContextState()
    it.addComputeGlobal('pull_work',f'pull_work+smd_delta*deriv(energy{FORCE_GROUP},smd_center)+0.5*smd_k*smd_delta^2')
    it.addComputeGlobal('smd_center','smd_center+smd_delta')
    it.addComputePerDof('v','v+dt*f/m')
    it.addConstrainVelocities()
    it.addComputePerDof('x','x+0.5*dt*v')
    it.addComputePerDof('v','a*v+b*sqrt(kT/m)*gaussian')
    it.addComputePerDof('x','x+0.5*dt*v')
    it.addComputePerDof('x1','x')
    it.addConstrainPositions()
    it.addComputePerDof('v','v+(x-x1)/dt')
    it.setRandomNumberSeed(seed)
    return it
