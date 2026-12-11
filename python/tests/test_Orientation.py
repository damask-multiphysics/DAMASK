# SPDX-License-Identifier: AGPL-3.0-or-later
import itertools

import numpy as np
import pytest
from matplotlib import pyplot as plt
from PIL import Image

from damask import Rotation
from damask import Orientation
from damask import Table
from damask import Crystal
from damask import util
from damask import grid
from damask import tensor
from damask import _crystal
from damask import _orientation

crystal_families = set(_crystal.lattice_symmetries.values())


@pytest.fixture
def res_path(res_path_base):
    """Directory containing testing resources."""
    return res_path_base/'Orientation'

@pytest.fixture
def set_of_rodrigues(set_of_quaternions):
    return Rotation(set_of_quaternions).as_Rodrigues_vector()

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shape',[None,5,(4,6)])
def test_equal(np_rng,family,shape):
    R = Rotation.from_random(shape,rng=np_rng)
    assert Orientation(R,family=family) == Orientation(R,family=family) if shape is None else \
            (Orientation(R,family=family) == Orientation(R,family=family)).all()

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shape',[None,5,(4,6)])
def test_unequal(np_rng,family,shape):
    R = Rotation.from_random(shape,rng=np_rng)
    assert not ( Orientation(R,family=family) != Orientation(R,family=family) if shape is None else \
                (Orientation(R,family=family) != Orientation(R,family=family)).any())


@pytest.mark.parametrize('shape',[None,5,(4,6)])
def test_comparison_NotImplemented(np_rng,shape):
    R = Orientation.from_random(family='cubic',shape=shape,rng=np_rng)
    assert type(R != None) is bool
    assert type(R == None) is bool
    assert type(R != 15) is bool
    assert type(R == 15) is bool


@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shape',[None,5,(4,6)])
def test_close(np_rng,family,shape):
    R = Orientation.from_random(family=family,shape=shape,rng=np_rng)
    assert R.isclose(R.reduced).all() and R.allclose(R.reduced)

@pytest.mark.parametrize('a,b',[(dict(rotation=[1,0,0,0],family='triclinic'),
                                 dict(rotation=[0.5,0.5,0.5,0.5],family='triclinic')),
                                (dict(rotation=[1,0,0,0],family='cubic'),
                                 dict(rotation=[1,0,0,0],family='hexagonal')),
                               ])
def test_unequal_family(a,b):
    assert Orientation(**a) != Orientation(**b)

@pytest.mark.parametrize('a,b',[
                                (dict(rotation=[1,0,0,0],lattice='cF',a=1),
                                 dict(rotation=[1,0,0,0],lattice='cF',a=2)),
                               ])
def test_unequal_lattice(a,b):
    assert Orientation(**a) != Orientation(**b)

@pytest.mark.parametrize('kwargs',[
                                   dict(lattice='aP',                  alpha=np.pi/4,beta=np.pi/3,             ),
                                   dict(lattice='mP',            c=1.2,alpha=np.pi/4,             gamma=np.pi/2),
                                   dict(lattice='oP',            c=1.2,alpha=np.pi/4,                          ),
                                   dict(lattice='oS',a=1.0,      c=2.0,alpha=np.pi/2,beta=np.pi/3,             ),
                                   dict(lattice='tP',a=1.0,b=1.2,                                              ),
                                   dict(lattice='tI',                  alpha=np.pi/3,                          ),
                                   dict(lattice='hP',                                             gamma=np.pi/2),
                                   dict(lattice='cI',a=1.0,      c=2.0,alpha=np.pi/2,beta=np.pi/2,             ),
                                   dict(lattice='cF',                                beta=np.pi/3,             ),
                                  ])
def test_invalid_init(kwargs):
    with pytest.raises(ValueError):
        Orientation(**kwargs)

@pytest.mark.parametrize('invalid_family',[None,'fcc','bcc','hello'])
def test_invalid_family_init(invalid_family):
    with pytest.raises(KeyError):
        Orientation(family=invalid_family)

@pytest.mark.parametrize('invalid_lattice',[None,'fcc','bcc','hello'])
def test_invalid_lattice_init(invalid_lattice):
    with pytest.raises(KeyError):
        Orientation(lattice=invalid_lattice)

@pytest.mark.parametrize('kwargs',[
                                   dict(lattice='aP',a=1.0,b=1.1,c=1.2,alpha=np.pi/4,beta=np.pi/3,gamma=np.pi/2),
                                   dict(lattice='mP',a=1.0,b=1.1,c=1.2,              beta=np.pi/3              ),
                                   dict(lattice='oS',a=1.0,b=1.1,c=1.2,                                        ),
                                   dict(lattice='tI',a=1.0,      c=1.2,                                        ),
                                   dict(lattice='hP',a=1.0                                                     ),
                                   dict(lattice='cI',a=1.0,                                                    ),
                                  ])
def test_repr(np_rng,kwargs):
    o = Orientation.from_random(**kwargs,rng=np_rng)
    assert isinstance(o.__repr__(),str)

@pytest.mark.parametrize('kwargs',[
                                   dict(lattice='aP',a=1.0,b=1.1,c=1.2,alpha=np.pi/4,beta=np.pi/3,gamma=np.pi/2),
                                   dict(lattice='mP',a=1.0,b=1.1,c=1.2,              beta=np.pi/3              ),
                                   dict(lattice='oS',a=1.0,b=1.1,c=1.2,                                        ),
                                   dict(lattice='tI',a=1.0,      c=1.2,                                        ),
                                   dict(lattice='hP',a=1.0                                                     ),
                                   dict(lattice='cI',a=1.0,                                                    ),
                                  ])
def test_copy(np_rng,kwargs):
    o = Orientation.from_random(**kwargs,rng=np_rng)
    p = o.copy(rotation=Rotation.from_random(rng=np_rng))
    assert o != p

def test_from_quaternion():
    assert np.all(Orientation.from_quaternion(q=np.array([1,0,0,0]),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_Euler_angles():
    assert np.all(Orientation.from_Euler_angles(phi=np.zeros(3),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_axis_angle():
    assert np.all(Orientation.from_axis_angle(n_omega=[1,0,0,0],family='triclinic').as_matrix()
                == np.eye(3))

def test_from_basis():
    assert np.all(Orientation.from_basis(basis=np.eye(3),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_matrix():
    assert np.all(Orientation.from_matrix(R=np.eye(3),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_Rodrigues_vector():
    assert np.all(Orientation.from_Rodrigues_vector(rho=np.array([0,0,1,0]),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_homochoric():
    assert np.all(Orientation.from_homochoric(h=np.zeros(3),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_cubochoric():
    assert np.all(Orientation.from_cubochoric(x=np.zeros(3),family='triclinic').as_matrix()
                == np.eye(3))

def test_from_spherical_component():
    assert np.all(Orientation.from_spherical_component(center=Rotation(),
                                                       sigma=0.0,shape=1,family='triclinic').as_matrix()
                == np.eye(3))

def test_from_fiber_component(np_rng):
    crystal = np_rng.random(2) * [180,360]
    sample = np_rng.random(2) * [180,360]
    r = Rotation.from_fiber_component(crystal=crystal,sample=sample,
                                      sigma=0.0,shape=1,rng=0)
    assert np.all(Orientation.from_fiber_component(crystal=crystal,sample=sample,
                                                   sigma=0.0,shape=None,rng=0,lattice='cI').quaternion
                == r.quaternion)

@pytest.mark.parametrize('crystal,sample,direction,color',[([np.pi/4,0],[np.pi/2,0],[1,0,0],[0,1,0]),
                                                            ([np.arccos(3**(-.5)),np.pi/4,0],[0,0],[0,0,1],[0,0,1])])
def test_fiber_IPF(assert_allclose,crystal,sample,direction,color):
    fiber = Orientation.from_fiber_component(crystal=crystal,sample=sample,family='cubic',shape=200)
    assert_allclose(fiber.IPF_color(direction),color)


@pytest.mark.parametrize('kwargs',[
                                   dict(lattice='aP',a=1.0,b=1.1,c=1.2,alpha=np.pi/4.5,beta=np.pi/3.5,gamma=np.pi/2.5),
                                   dict(lattice='mP',a=1.0,b=1.1,c=1.2,                beta=np.pi/3.5),
                                   dict(lattice='oS',a=1.0,b=1.1,c=1.2,),
                                   dict(lattice='tI',a=1.0,      c=1.2,),
                                   dict(lattice='hP',a=1.0             ),
                                   dict(lattice='cI',a=1.0,            ),
                                  ])
def test_from_directions(np_rng,kwargs):
    for a,b in np_rng.random((10,2,3)):
        c = np.cross(b,a)
        if np.allclose(c,0): continue
        o = Orientation.from_directions(uvw=a,hkl=c,**kwargs)
        x = o.to_frame(uvw=a)
        z = o.to_frame(hkl=c)
        assert np.isclose(np.dot(x,np.array([1,0,0])),1) \
            and np.isclose(np.dot(z,np.array([0,0,1])),1)

@pytest.mark.parametrize('function',[Orientation.from_random,
                                     Orientation.from_quaternion,
                                     Orientation.from_Euler_angles,
                                     Orientation.from_axis_angle,
                                     Orientation.from_basis,
                                     Orientation.from_matrix,
                                     Orientation.from_Rodrigues_vector,
                                     Orientation.from_homochoric,
                                     Orientation.from_cubochoric,
                                     Orientation.from_spherical_component,
                                     Orientation.from_fiber_component,
                                     Orientation.from_directions])
def test_invalid_from(function):
    with pytest.raises(TypeError):
        function(c=.1,degrees=True,invalid=66)

def test_negative_angle():
    with pytest.raises(ValueError):
        Orientation(lattice='aP',a=1,b=2,c=3,alpha=45,beta=45,gamma=-45,degrees=True)               # noqa

def test_excess_angle():
    with pytest.raises(ValueError):
        Orientation(lattice='aP',a=1,b=2,c=3,alpha=45,beta=45,gamma=90.0001,degrees=True)           # noqa

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('angle',[10,20,30,40])
def test_average(angle,family):
    o = Orientation.from_axis_angle(family=family,n_omega=[[0,0,1,10],[0,0,1,angle]],degrees=True)
    avg_angle = o.average().as_axis_angle(degrees=True,pair=True)[1]
    assert np.isclose(avg_angle,10+(angle-10)/2.)

@pytest.mark.parametrize('family',crystal_families)
def test_reduced_equivalent(np_rng,family):
    i = Orientation(family=family)
    o = Orientation.from_random(family=family,rng=np_rng)
    eq = o.equivalent
    FZ = np.argmin(abs(eq.misorientation(i.broadcast_to(len(eq))).as_axis_angle(pair=True)[1]))
    assert o.reduced == eq[FZ]

@pytest.mark.parametrize('family',crystal_families)
def test_reduced_isclose(np_rng,family):
    o = Orientation.from_random(family=family,rng=np_rng)
    assert o.isclose(o.reduced,atol=1e-15)

@pytest.mark.parametrize('family',crystal_families)
def test_reduced_corner_cases(np_rng,family):
    # test whether there is always exactly one sym-eq rotation that falls into the FZ
    N = np_rng.integers(10,40)
    size = np.ones(3)*np.pi**(2./3.)
    g = grid.coordinates0_node([N+1,N+1,N+1],size,-size*.5)
    evenly_distributed = Orientation.from_cubochoric(x=g,family=family)
    assert evenly_distributed.shape == evenly_distributed.reduced.shape

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('N',[1,8,32])
def test_disorientation(np_rng,family,N):
    o = Orientation.from_random(family=family,shape=N,rng=np_rng)
    p = Orientation.from_random(family=family,shape=N,rng=np_rng)

    d,ops = o.disorientation(p,return_operators=True)

    for n in range(N):
        assert np.allclose(d[n].as_quaternion(),
                           o[n].equivalent[ops[n][0]]
                               .misorientation(p[n].equivalent[ops[n][1]])
                               .as_quaternion()) \
            or np.allclose((~d)[n].as_quaternion(),
                              o[n].equivalent[ops[n][0]]
                                  .misorientation(p[n].equivalent[ops[n][1]])
                                  .as_quaternion())

def disorientation_full_search(o,other):
    """Reference: exhaustive search over all N^2 equivalents (same crystal family)."""
    blend = util.shapeblender( o.shape,other.shape)
    s_m   = util.shapeshifter( o.shape,blend,mode='right')
    s_o   = util.shapeshifter(other.shape,blend,mode='left')

    s =     o.broadcast_to(s_m).equivalent
    e = other.broadcast_to(s_o).equivalent

    r_  = s[:,np.newaxis,...].misorientation(e[np.newaxis,:,...])
    _r  = ~r_
    shp = r_.shape[2:]

    forward = r_.in_disorientation_FZ()
    reverse = _r.in_disorientation_FZ()
    ok  = forward | reverse
    ok &= (np.cumsum(ok.reshape((-1,*shp)),axis=0) == 1).reshape(ok.shape)
    r = np.where(np.any((ok&forward)[...,np.newaxis],axis=(0,1),keepdims=True),
                 r_.quaternion,
                 _r.quaternion)
    loc  = np.where(ok)
    sort = 0 if len(loc) == 2 else np.lexsort(loc[:1:-1])

    return r[ok][sort].reshape((*shp,4)),(np.vstack(loc[:2]).T)[sort].reshape((*shp,2))


@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shapes',[[None,None],
                                   [None,7],
                                   [5,None],
                                   [(1,),(5,)],
                                   [[2,3,4],[2,3,4]],
                                   [[2,3],[3,4]],
                                   [[3,4],[4,5]],
                                   [[2,1,3],[3,2]],
                                   [1000,1000]])
def test_disorientation_matches_full_search(np_rng,family,shapes):
    o = Orientation.from_random(family=family,shape=shapes[0],rng=np_rng)
    p = Orientation.from_random(family=family,shape=shapes[1],rng=np_rng)

    d,ops = o.disorientation(p,return_operators=True)
    quaternion,operators = disorientation_full_search(o,p)

    assert d.shape == quaternion.shape[:-1] == ops.shape[:-1]
    assert np.allclose(d.quaternion,quaternion)
    assert (ops == operators).all()

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('N',[1,10])
def test_disorientation_smallest_angle(assert_allclose,np_rng,family,N):
    o = Orientation.from_random(family=family,shape=N,rng=np_rng)
    p = Orientation.from_random(family=family,shape=N,rng=np_rng)

    angles = o.equivalent[:,np.newaxis].misorientation_angle(p.equivalent[np.newaxis,:])
    angles = angles.reshape((-1,N))

    assert_allclose(o.disorientation(p).as_axis_angle(pair=True)[1],
                    angles.min(axis=0),
                    atol=1e-7,rtol=0)

@pytest.mark.parametrize('family',crystal_families)
def test_disorientation_boundary_of_FZ(family):
    # rotations by multiples of 15 degrees about low-index axes include
    # ambiguous cases with several equivalents of smallest angle
    axes   = np.array([[0,0,1],[1,0,0],[0,1,0],[1,1,0],[1,1,1],[1,0,1],[0,1,1],[1,-1,0]])
    angles = np.radians(np.arange(0,180,15))
    rot    = Rotation.from_axis_angle(np.array([[*(x/np.linalg.norm(x)),a] for x in axes for a in angles]))
    o = Orientation(rotation=np.tile([1.,0.,0.,0.],(len(rot),1)),family=family)
    p = Orientation(rotation=rot,family=family)

    d,ops = o.disorientation(p,return_operators=True)
    quaternion,operators = disorientation_full_search(o,p)

    assert np.allclose(d.quaternion,quaternion)
    assert (ops == operators).all()

@pytest.mark.parametrize('family',crystal_families)
def test_disorientation360(assert_allclose,family):
    o_1 = Orientation(Rotation(),family=family)
    o_2 = Orientation.from_Euler_angles(family=family,phi=[360,0,0],degrees=True)
    assert_allclose((o_1.disorientation(o_2)).as_matrix(),np.eye(3))

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shapes',[[None,None],
                                   [[2,3,4],[2,3,4]],
                                   [[3,4],[4,3]],
                                   [1000,1000]])
def test_disorientation_angle(assert_allclose,np_rng,family,shapes):
    o_1 = Orientation.from_random(shape=shapes[0],family=family,rng=np_rng)
    o_2 = Orientation.from_random(shape=shapes[1],family=family,rng=np_rng)
    angle = o_1.disorientation_angle(o_2)
    full = o_1.disorientation(o_2).as_axis_angle(pair=True)[1]
    assert_allclose(angle,full,atol=1e-7,rtol=0)

@pytest.mark.parametrize('shapes',[[None,None,()],
                                   [[2,3,4],[2,3,4],(2,3,4)],
                                   [[3,4],[4,5],(3,4,5)],
                                   [[3,2,4],[2,4,6],(3,2,4,6)],
                                   [[3,4,4],[4,4,2],(3,4,4,2)],
                                   [100,100,(100,)]])
def test_shape_blending(np_rng,shapes):
    me,other,blend = shapes
    o_1 = Orientation.from_random(shape=me,family='triclinic',rng=np_rng)
    o_2 = Orientation.from_random(shape=other,family='triclinic',rng=np_rng)
    angle = o_1.misorientation_angle(o_2)
    full = o_1.misorientation(o_2)
    composition = o_1*o_2
    assert angle.shape == full.shape == composition.shape == blend

family_pairs = list(itertools.permutations(sorted(crystal_families),2))

@pytest.mark.parametrize('families',family_pairs)
@pytest.mark.parametrize('N',[1,12])
def test_disorientation_mixed_symmetry(assert_allclose,np_rng,families,N):
    a,b = families
    o = Orientation.from_random(family=a,shape=N,rng=np_rng)
    p = Orientation.from_random(family=b,shape=N,rng=np_rng)

    d,ops = o.disorientation(p,return_operators=True)

    assert d.family == a
    angles = o.equivalent[:,np.newaxis].misorientation_angle(p.equivalent[np.newaxis,:]).reshape((-1,N))
    assert_allclose(d.as_axis_angle(pair=True)[1],angles.min(axis=0),atol=1e-7,rtol=0)
    for n in range(N):
        assert np.allclose(d[n].as_quaternion(),
                           (o[n].equivalent[ops[n][0]]*~p[n].equivalent[ops[n][1]]).as_quaternion())

@pytest.mark.parametrize('families',family_pairs)
@pytest.mark.parametrize('left,right',[
                                       ((2,3,2),(2,3,2)),
                                       ((2,2),(4,4)),
                                       ((3,1),(1,3)),
                                       (None,(3,)),
                                       ((3,),None),
                                      ])
def test_disorientation_mixed_symmetry_blending(np_rng,families,left,right):
    o = Orientation.from_random(family=families[0],shape=left,rng=np_rng)
    p = Orientation.from_random(family=families[1],shape=right,rng=np_rng)
    blend = util.shapeblender(o.shape,p.shape)
    d = o.disorientation(p)
    assert d.shape == blend
    for loc in np_rng.integers(0,blend,(10,len(blend))):
        l = () if  left is None else tuple(np.minimum(np.array(left )-1,loc[:len(left)]))
        r = () if right is None else tuple(np.minimum(np.array(right)-1,loc[-len(right):]))
        assert o[l].disorientation(p[r]).isclose(d[tuple(loc)])

@pytest.mark.parametrize('families',family_pairs)
@pytest.mark.parametrize('shapes',[[None,None],
                                   [[2,3,4],[2,3,4]],
                                   [[3,4],[4,3]],
                                   [1000,1000]])
def test_disorientation_mixed_symmetry_angle(assert_allclose,np_rng,families,shapes):
    o_1 = Orientation.from_random(shape=shapes[0],family=families[0],rng=np_rng)
    o_2 = Orientation.from_random(shape=shapes[1],family=families[1],rng=np_rng)
    full = o_1.disorientation(o_2).as_axis_angle(pair=True)[1]
    assert_allclose(o_1.disorientation_angle(o_2),full,atol=1e-7,rtol=0)
    if shapes[0] == shapes[1]:                                                                      # swapped arguments blend differently otherwise
        assert_allclose(o_2.disorientation_angle(o_1),full,atol=1e-7,rtol=0)

@pytest.mark.parametrize('families',family_pairs)
def test_disorientation_mixed_symmetry_equivalents(assert_allclose,np_rng,families):
    a,b = families
    o = Orientation.from_random(family=a,shape=20,rng=np_rng)
    p = Orientation.from_random(family=b,shape=20,rng=np_rng)
    ref = o.disorientation_angle(p)
    # result is invariant to symmetrically equivalent descriptions of either crystal
    sym_o = o.symmetry_operations[np_rng.integers(len(o.symmetry_operations),size=20)]
    sym_p = p.symmetry_operations[np_rng.integers(len(p.symmetry_operations),size=20)]
    assert_allclose(o.copy(sym_o*o).disorientation_angle(p.copy(sym_p*p)),ref,atol=1e-7,rtol=0)

@pytest.mark.parametrize('families',family_pairs)
def test_disorientation_mixed_symmetry_zero(assert_allclose,families):
    o = Orientation(family=families[0])
    p = Orientation(family=families[1])
    assert_allclose(o.disorientation_angle(p),0.,atol=1e-7,rtol=0)
    assert_allclose(o.disorientation(p).as_axis_angle(pair=True)[1],0.,atol=1e-7,rtol=0)

def test_disorientation_mixed_symmetry_near_tie(assert_allclose):
    # two equivalents differ by less than 1e-6 in the scalar part of their quaternion:
    # the one with the smallest angle has to be selected
    o = Orientation([0.1554982986338419,0.6025450620788079,0.6366259994998249,-0.45548552561774686],
                    family='tetragonal')
    p = Orientation([0.5174769814262847,-0.04496763669031155,-0.6981559226625718,-0.49272080633519183],
                    family='orthorhombic')
    smallest = o.equivalent[:,np.newaxis].misorientation_angle(p.equivalent[np.newaxis,:]).min()
    assert_allclose(o.disorientation_angle(p),smallest,atol=1e-10,rtol=0)
    assert_allclose(p.disorientation_angle(o),smallest,atol=1e-10,rtol=0)

def group(generators):
    G = [np.eye(3)]
    changed = True
    while changed:
        changed = False
        for g in list(G):
            for h in generators:
                n = g@h
                if not any(np.allclose(n,x) for x in G):
                    G.append(n)
                    changed = True
    return np.array(G)

def test_disorientation_cubic_hexagonal_independent(assert_allclose,np_rng):
    """Compare with brute force on rotation matrices and symmetry groups generated independently."""
    Rz = lambda t: np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
    Rx = lambda t: np.array([[1,0,0],[0,np.cos(t),-np.sin(t)],[0,np.sin(t),np.cos(t)]])
    cubic     = group([Rz(np.pi/2),np.array([[0,0,1],[1,0,0],[0,1,0]],dtype=float)])
    hexagonal = group([Rz(np.pi/3),Rx(np.pi)])
    assert len(cubic) == 24 and len(hexagonal) == 12

    def smallest_angle(g_c,g_h):
        trace = max(np.trace((T@g_h)@(S@g_c).T) for T in hexagonal for S in cubic)
        return np.arccos(np.clip((trace-1)/2,-1,1))

    o = Orientation.from_random(family='cubic',shape=25,rng=np_rng)
    p = Orientation.from_random(family='hexagonal',shape=25,rng=np_rng)
    reference = [smallest_angle(m_c,m_h) for m_c,m_h in zip(o.as_matrix(),p.as_matrix())]
    assert_allclose(o.disorientation_angle(p),reference,atol=1e-7,rtol=0)

    # Burgers orientation relationship (110)_bcc || (0001)_hcp, [-111]_bcc || [2-1-10]_hcp:
    # the same angle for all symmetry-equivalent parents, independent of the order of arguments
    x = np.array([-1.,1.,1.])/np.sqrt(3)
    z = np.array([1.,1.,0.])/np.sqrt(2)
    bcc = Orientation(family='cubic')
    hcp = Orientation(Rotation.from_matrix(np.stack([x,np.cross(z,x),z])),family='hexagonal')
    expected = smallest_angle(bcc.as_matrix(),hcp.as_matrix())
    for variant in bcc.symmetry_operations:
        assert_allclose(Orientation(variant,family='cubic').disorientation_angle(hcp),expected,atol=1e-7,rtol=0)
    assert_allclose(hcp.disorientation_angle(bcc),expected,atol=1e-7,rtol=0)

rotations_180 = [[0,0,1],[1,0,0],[0,1,0],[1,1,0],[0,1,1],[1,0,1],[1,1,1],[1,2,3],[0.6,0.8,0]]

@pytest.mark.parametrize('family',crystal_families)
def test_in_FZ_rotation_180(family):
    axes = np.array(rotations_180,dtype=float)
    q = np.hstack([np.zeros((len(axes),1)),axes/np.linalg.norm(axes,axis=1,keepdims=True)])
    o = Orientation(q,family=family)
    match family:
        case 'monoclinic':
            expected = axes[:,1] == 0                                                               # unique axis is y
        case 'triclinic':
            expected = np.ones(len(axes),dtype=bool)
        case _:
            expected = np.zeros(len(axes),dtype=bool)                                               # fundamental zone is bounded
    assert (o.in_FZ == expected).all()
    assert (o.in_disorientation_FZ() == (expected if family in ['monoclinic','triclinic'] else False)).all()

def test_in_disorientation_FZ_triclinic_inversion(np_rng):
    # rotation and its inverse are equivalent for same-family disorientations: exactly one is in the zone
    o = Orientation.from_random(shape=1000,family='triclinic',rng=np_rng)
    forward,reverse = o.in_disorientation_FZ(),(~o).in_disorientation_FZ()
    q = np.where(o.quaternion[...,:1] < 0.,-o.quaternion,o.quaternion)
    assert (forward | reverse).all()
    assert np.logical_xor(forward,reverse)[np.abs(np.sum(q[...,1:],axis=-1)) > 1.e-4].all()      # both on boundary (tolerance)

@pytest.mark.parametrize('family',['monoclinic','triclinic'])
def test_in_disorientation_FZ_unbounded(np_rng,family):
    # lower bounds at -inf must also work for array-valued inputs
    o = Orientation.from_random(shape=16,family=family,rng=np_rng)
    assert o.in_disorientation_FZ().shape == (16,)

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('axis',rotations_180)
def test_disorientation_rotation_180(assert_allclose,family,axis):
    # rotation by 180 degree has infinite Rodrigues-Frank vector
    n = np.array(axis,dtype=float)/np.linalg.norm(axis)
    o = Orientation(family=family)
    p = Orientation(Rotation.from_axis_angle(np.array([*n,np.pi])),family=family)

    d,ops = o.disorientation(p,return_operators=True)
    quaternion,operators = disorientation_full_search(o,p)
    assert np.allclose(d.quaternion,quaternion) and (ops == operators).all()

    smallest = o.equivalent[:,np.newaxis].misorientation_angle(p.equivalent[np.newaxis,:]).min()
    assert_allclose(d.as_axis_angle(pair=True)[1],smallest,atol=1e-7,rtol=0)
    assert_allclose(o.disorientation_angle(p),smallest,atol=1e-7,rtol=0)

@pytest.mark.parametrize('family',crystal_families)
def test_disorientation_zero(assert_allclose,set_of_quaternions,family):
    o = Orientation.from_quaternion(q=set_of_quaternions,family=family)
    assert_allclose(o.disorientation_angle(o),0.0,atol=1e-7,rtol=0.)
    assert_allclose(o.disorientation(o).as_axis_angle(pair=True)[1],0.,atol=1e-15,rtol=0.)

@pytest.mark.parametrize('color',[{'label':'red',  'RGB':[1,0,0],'direction':[0,0,1]},
                                  {'label':'green','RGB':[0,1,0],'direction':[0,1,1]},
                                  {'label':'blue', 'RGB':[0,0,1],'direction':[1,1,1]}])
@pytest.mark.parametrize('proper',[True,False])
def test_IPF_cubic(assert_allclose,color,proper):
    cube = Orientation(family='cubic')
    for direction in set(itertools.permutations(np.array(color['direction']))):
        assert_allclose(np.array(color['RGB']),
                        cube.IPF_color(vector=np.array(direction),proper=proper))

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('proper',[True,False])
def test_IPF_equivalent(assert_allclose,np_rng,set_of_quaternions,family,proper):
    direction = np_rng.random(3)*2.0-1.0
    o = Orientation(rotation=set_of_quaternions,family=family).equivalent
    color = o.IPF_color(vector=direction,proper=proper)
    assert_allclose(np.broadcast_to(color[0,...],color.shape),color)

@pytest.mark.parametrize('relation',[None,'Peter','Paul'])
def test_unknown_relation(relation):
    with pytest.raises(KeyError):
        Orientation(lattice='cF').related(relation)                                                 # noqa

@pytest.mark.parametrize('relation,lattice,a,b,c,alpha,beta,gamma',
                        [
                         ('Bain',   'aP',0.5,2.0,3.0,0.8,0.5,1.2),
                         ('KS',     'mP',1.0,2.0,3.0,np.pi/2,0.5,np.pi/2),
                         ('Pitsch', 'oI',0.5,1.5,3.0,np.pi/2,np.pi/2,np.pi/2),
                         ('Burgers','tP',0.5,0.5,3.0,np.pi/2,np.pi/2,np.pi/2),
                         ('GT',     'hP',1.0,None,1.6,np.pi/2,np.pi/2,2*np.pi/3),
                         ('Burgers','cF',1.0,1.0,None,np.pi/2,np.pi/2,np.pi/2),
                        ])
def test_unknown_relation_lattice(relation,lattice,a,b,c,alpha,beta,gamma):
    with pytest.raises(KeyError):
        Orientation(lattice=lattice,
                    a=a,b=b,c=c,
                    alpha=alpha,beta=beta,gamma=gamma).related(relation)                            # noqa

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('proper',[True,False])
def test_in_SST(family,proper):
    assert Orientation(family=family).in_SST(np.zeros(3),proper)

@pytest.mark.parametrize('function',['in_SST','IPF_color'])
def test_invalid_argument(function):
    o = Orientation(family='cubic')                                                                 # noqa
    with pytest.raises(ValueError):
        eval(f'o.{function}(np.ones(4))')

@pytest.mark.parametrize('model',['Bain','KS','GT','GT_prime','NW','Pitsch','Burgers'])
@pytest.mark.parametrize('lattice',['cF','cI'])                                                     # will be adjusted for Burgers
def test_relationship_reference(assert_allclose,update,res_path,model,lattice):
    lattice_ = 'hP' if lattice=='cF' and model=='Burgers' else lattice
    reference = res_path/f'{lattice_}_{model}.txt'
    o = Orientation(lattice=lattice_)
    eu = o.related(model).as_Euler_angles(degrees=True)
    if update:
        coords = np.array([(1,i+1) for i,x in enumerate(eu)])
        Table({'Eulers':(3,)},eu).set('pos',coords).save(reference)
    assert_allclose(eu,Table.load(reference).get('Eulers'))

@pytest.mark.parametrize('lattice,a,b,c,alpha,beta,gamma',
                        [
                         ('aP',0.5,2.0,3.0,0.8,0.5,1.2),
                         ('mP',1.0,2.0,3.0,np.pi/2,0.5,np.pi/2),
                         ('oI',0.5,1.5,3.0,np.pi/2,np.pi/2,np.pi/2),
                         ('tP',0.5,0.5,3.0,np.pi/2,np.pi/2,np.pi/2),
                         ('hP',1.0,1.0,1.6,np.pi/2,np.pi/2,2*np.pi/3),
                         ('cF',1.0,1.0,1.0,np.pi/2,np.pi/2,np.pi/2),
                        ])
@pytest.mark.parametrize('kw',['uvw','hkl'])
@pytest.mark.parametrize('with_symmetry',[False,True])
@pytest.mark.parametrize('shape',[None,1,(12,24)])
@pytest.mark.parametrize('vector_shape',[3,(4,3),(4,8,3)])
def test_to_frame(np_rng,shape,lattice,a,b,c,alpha,beta,gamma,vector_shape,kw,with_symmetry):
    o = Orientation.from_random(shape=shape,
                                lattice=lattice,
                                a=a,b=b,c=c,
                                alpha=alpha,beta=beta,gamma=gamma)
    vector = np_rng.random(vector_shape)
    assert o.to_frame(**{kw:vector,'with_symmetry':with_symmetry}).shape \
        == (o.symmetry_operations.shape if with_symmetry else ()) \
            + util.shapeblender(o.shape,vector.shape[:-1]) \
            + vector.shape[-1:]


@pytest.mark.parametrize('lattice,mode,vector,N_sym',
                        [('hP','plane',[0,0,0,1],6),
                         ('hP','direction',[0,0,0,1],6),
                         ('hP','plane',[1,-1, 0,0],2),
                         ('hP','plane',[0,-1, 1,0],2),
                         ('hP','plane',[1, 0,-1,0],2),
                         ('hP','direction',[2,-1,-1,0],2),
                         ('hP','direction',[-1,2,-1,0],2),
                         ('hP','direction',[-1,-1,2,0],2),
                         ('cI','plane',[0,0,1],4),
                         ('cI','direction',[0,0,1],4),
                         ('cF','direction',[0,1,1],2),
                         ('cF','direction',[1,1,1],3)])
def test_to_frame_symmetries(np_rng,lattice,mode,vector,N_sym):
    keyword = 'hkil' if mode == 'direction' else 'uvtw'
    if lattice != 'hP': keyword = keyword[:2] + keyword[3]
    o = Orientation.from_random(lattice=lattice,rng=np_rng)
    frame = o.to_frame(**{keyword:vector,'with_symmetry':True})
    shape_full = frame.shape[0]
    shape_reduced = np.unique(np.around(frame,11),axis=0).shape[0]
    assert shape_full//N_sym == shape_reduced


# https://doi.org/10.1016/0079-6425(94)00007-7, Fig. 22
@pytest.mark.parametrize('c_a,mode',
                        [(np.sqrt(2)*0.99,['c','c','c','c']),
                         (np.sqrt(2)*1.01,['c','c','c','t']),
                         (1.5*0.99,['c','c','c','t']),
                         (1.5*1.01,['c','c','t','t']),
                         (np.sqrt(3)*0.99,['c','c','t','t']),
                         (np.sqrt(3)*1.01,['t','c','t','t'])])
def test_Schmid_twin_direction(c_a,mode):
    O = Orientation(lattice='hP',c=c_a)
    expected = np.broadcast_to(np.array(mode).reshape(4,1),(4,6)).flatten()
    assert (np.where(O.Schmid(N_twin=[6,6,6,6])[...,2,2]>0,'c','t')==expected).all()


@pytest.mark.parametrize('lattice',['hP','cI','cF','tI'])
def test_Schmid_crystal_equivalence(np_rng,assert_allclose,lattice):
    shape = np_rng.integers(1,4,np_rng.integers(1,4))
    O = Orientation.from_random(shape=shape,lattice=lattice,
                                c=(1.2 if lattice == 'tI' else None),rng=np_rng)               # noqa
    c = Crystal(lattice=lattice,c=(1.2 if lattice == 'tI' else None))
    for mode in ['slip']+([] if lattice == 'tI' else ['twin']):
        Ps = O.Schmid(**{f'N_{mode}':'*'})
        for i in itertools.product(*map(range,tuple(shape))):
            P = ~O[i] @ c.Schmid(**{f'N_{mode}':'*'})
            idx = (slice(None),)+i+(slice(None),slice(None))
            assert_allclose(P,Ps[idx])
            #assert_allclose(P,Ps[:,*i,:,:])                                                        # ok for Python >= 3.13

@pytest.mark.parametrize('lattice',['hP','cI','cF','tI'])
def test_resolved_shear_stress(np_rng,assert_allclose,lattice):
    shape = np_rng.integers(1,4,np_rng.integers(1,4))
    sigma = np.diag(np_rng.permutation([0,0,1]))
    O = Orientation.from_random(shape=shape,lattice=lattice,
                                c=(1.2 if lattice == 'tI' else None),rng=np_rng)               # noqa
    for mode in ['slip']+([] if lattice == 'tI' else ['twin']):
        assert np.all(np.abs(O.resolved_shear_stress(**{f'N_{mode}':'*','sigma':sigma}))<0.5)

### vectorization tests ###

@pytest.mark.parametrize('lattice',['hP','cI','cF','tI'])
def test_Schmid_vectorization(np_rng,assert_allclose,lattice):
    shape = np_rng.integers(1,4,np_rng.integers(1,4))
    O = Orientation.from_random(shape=shape,lattice=lattice,
                                c=(1.2 if lattice == 'tI' else None),rng=np_rng)               # noqa
    for mode in ['slip']+([] if lattice == 'tI' else ['twin']):
        Ps = O.Schmid(**{f'N_{mode}':'*'})
        for i in itertools.product(*map(range,tuple(shape))):
            P = O[i].Schmid(**{f'N_{mode}':'*'})
            idx = (slice(None),)+i+(slice(None),slice(None))
            assert_allclose(P,Ps[idx])
            #assert_allclose(P,Ps[:,*i,:,:])                                                        # ok for Python >= 3.13

@pytest.mark.parametrize('lattice',['hP','cI','cF','tI'])
def test_resolved_shear_stress_vectorization(np_rng,assert_allclose,lattice):
    shape = np_rng.integers(1,4,np_rng.integers(1,4))
    sigma = tensor.symmetric(np_rng.random((3,3)))
    O = Orientation.from_random(shape=shape,lattice=lattice,
                                c=(1.2 if lattice == 'tI' else None),rng=np_rng)               # noqa
    for mode in ['slip']+([] if lattice == 'tI' else ['twin']):
        rsss = O.resolved_shear_stress(**{f'N_{mode}':'*','sigma':sigma})
        for i in itertools.product(*map(range,tuple(shape))):
            rss = O[i].resolved_shear_stress(**{f'N_{mode}':'*','sigma':sigma})
            idx = (slice(None),)+i
            assert_allclose(rss,rsss[idx])
            #assert_allclose(rss,rsss[:,*i])                                                        # ok for Python >= 3.13


@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shape',[(1,),(2,3),(4,3,2)])
def test_reduced_vectorization(np_rng,family,shape):
    o = Orientation.from_random(family=family,shape=shape,rng=np_rng)
    for i in itertools.product(*map(range,tuple(shape))):
        assert o[i].reduced == o[i].reduced


@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shape',[(1),(2,3),(4,3,2)])
@pytest.mark.parametrize('vector',np.array([[1,0,0],[1,2,3],[-1,1,-1]]))
@pytest.mark.parametrize('proper',[True,False])
def test_to_SST_vectorization(assert_allclose,np_rng,family,shape,vector,proper):
    o = Orientation.from_random(family=family,shape=shape,rng=np_rng)
    for r, theO in zip(o.to_SST(vector=vector,proper=proper).reshape((-1,3)),o.flatten()):
        assert_allclose(r,theO.to_SST(vector=vector,proper=proper))

@pytest.mark.parametrize('proper',[True,False])
@pytest.mark.parametrize('family',crystal_families)
def test_in_SST_vectorization(np_rng,family,proper):
    vecs = np_rng.random((20,4,3))
    result = Orientation(family=family).in_SST(vecs,proper).flatten()
    for r,v in zip(result,vecs.reshape((-1,3))):
        assert np.all(r == Orientation(family=family).in_SST(v,proper))

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('shape',[(1),(2,3),(4,3,2)])
@pytest.mark.parametrize('vector',np.array([[1,0,0],[1,2,3],[-1,1,-1]]))
@pytest.mark.parametrize('proper',[True,False])
@pytest.mark.parametrize('in_SST',[True,False])
def test_IPF_color_vectorization(assert_allclose,np_rng,family,shape,vector,proper,in_SST):
    o = Orientation.from_random(family=family,shape=shape,rng=np_rng)
    for r, theO in zip(o.IPF_color(vector,in_SST=in_SST,proper=proper).reshape((-1,3)),o.flatten()):
        assert_allclose(r,theO.IPF_color(vector,in_SST=in_SST,proper=proper))

@pytest.mark.parametrize('family',crystal_families)
def test_in_FZ_vectorization(set_of_rodrigues,family):
    result = Orientation.from_Rodrigues_vector(rho=set_of_rodrigues.reshape((-1,4,4)),family=family).in_FZ.reshape(-1)
    for r,rho in zip(result,set_of_rodrigues[:len(result)]):
        assert r == Orientation.from_Rodrigues_vector(rho=rho,family=family).in_FZ

@pytest.mark.parametrize('family',crystal_families)
def test_in_disorientation_FZ_vectorization(set_of_rodrigues,family):
    result = Orientation.from_Rodrigues_vector(rho=set_of_rodrigues.reshape((-1,4,4)),
                                        family=family).in_disorientation_FZ().reshape(-1)
    for r,rho in zip(result,set_of_rodrigues[:len(result)]):
        assert r == Orientation.from_Rodrigues_vector(rho=rho,family=family).in_disorientation_FZ()

@pytest.mark.parametrize('model',['Bain','KS','GT','GT_prime','NW','Pitsch'])
@pytest.mark.parametrize('lattice',['cF','cI'])
def test_relationship_vectorization(set_of_quaternions,lattice,model):
    r = Orientation(rotation=set_of_quaternions[:200].reshape((50,4,4)),lattice=lattice).related(model).reshape((-1,200))
    for i in range(r.shape[1]):
        assert (r[:,i] == Orientation(set_of_quaternions[i],lattice=lattice).related(model)).all()

### blending tests ###

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('left,right',[
                                       ((2,3,2),(2,3,2)),
                                       ((2,2),(4,4)),
                                       ((3,1),(1,3)),
                                       (None,None),
                                      ])
def test_disorientation_blending(np_rng,family,left,right):
    o = Orientation.from_random(family=family,shape=left,rng=np_rng)
    p = Orientation.from_random(family=family,shape=right,rng=np_rng)
    blend = util.shapeblender(o.shape,p.shape)
    for loc in np_rng.integers(0,blend,(10,len(blend))):
        l = () if  left is None else tuple(np.minimum(np.array(left )-1,loc[:len(left)]))
        r = () if right is None else tuple(np.minimum(np.array(right)-1,loc[-len(right):]))
        assert o[l].disorientation(p[r]).isclose(o.disorientation(p)[tuple(loc)])

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('left,right',[
                                       ((2,3,2),(2,3,2)),
                                       ((2,2),(4,4)),
                                       ((3,1),(1,3)),
                                       (None,(3,)),
                                       (None,()),
                                      ])
def test_IPF_color_blending(assert_allclose,np_rng,family,left,right):
    o = Orientation.from_random(family=family,shape=left,rng=np_rng)
    v = np_rng.random(right+(3,))
    blend = util.shapeblender(o.shape,v.shape[:-1])
    for loc in np_rng.integers(0,blend,(10,len(blend))):
        l = () if  left is None else tuple(np.minimum(np.array(left )-1,loc[:len(left)]))
        r = () if right is None else tuple(np.minimum(np.array(right)-1,loc[-len(right):]))
        assert_allclose(o[l].IPF_color(v[r]),
                        o.IPF_color(v)[tuple(loc)])

@pytest.mark.parametrize('family',crystal_families)
@pytest.mark.parametrize('left,right',[
                                       ((2,3,2),(2,3,2)),
                                       ((2,2),(4,4)),
                                       ((3,1),(1,3)),
                                       (None,(3,)),
                                      ])
def test_to_SST_blending(assert_allclose,np_rng,family,left,right):
    o = Orientation.from_random(family=family,shape=left,rng=np_rng)
    v = np_rng.random(right+(3,))
    blend = util.shapeblender(o.shape,v.shape[:-1])
    for loc in np_rng.integers(0,blend,(10,len(blend))):
        l = () if  left is None else tuple(np.minimum(np.array(left )-1,loc[:len(left)]))
        r = () if right is None else tuple(np.minimum(np.array(right)-1,loc[-len(right):]))
        assert_allclose(o[l].to_SST(v[r]),
                        o.to_SST(v)[tuple(loc)])

@pytest.mark.parametrize('lattice,a,b,c,alpha,beta,gamma',
                        [
                          ('aP',0.5,2.0,3.0,0.8,0.5,1.2),
                          ('mP',1.0,2.0,3.0,np.pi/2,0.5,np.pi/2),
                          ('oI',0.5,1.5,3.0,np.pi/2,np.pi/2,np.pi/2),
                          ('tP',0.5,0.5,3.0,np.pi/2,np.pi/2,np.pi/2),
                          ('hP',1.0,1.0,1.6,np.pi/2,np.pi/2,2*np.pi/3),
                          ('cF',1.0,1.0,1.0,np.pi/2,np.pi/2,np.pi/2),
                        ])
@pytest.mark.parametrize('left,right',[
                                       ((2,3,2),(2,3,2)),
                                       ((2,2),(4,4)),
                                       ((3,1),(1,3)),
                                       (None,(3,)),
                                      ])
def test_to_frame_blending(assert_allclose,np_rng,lattice,a,b,c,alpha,beta,gamma,left,right):
    o = Orientation.from_random(shape=left,
                                lattice=lattice,
                                a=a,b=b,c=c,
                                alpha=alpha,beta=beta,gamma=gamma,
                                rng=np_rng)
    v = np_rng.random(right+(3,))
    blend = util.shapeblender(o.shape,v.shape[:-1])
    for loc in np_rng.integers(0,blend,(10,len(blend))):
        l = () if  left is None else tuple(np.minimum(np.array(left )-1,loc[:len(left)]))
        r = () if right is None else tuple(np.minimum(np.array(right)-1,loc[-len(right):]))
    assert_allclose(o[l].to_frame(uvw=v[r]),
                    o.to_frame(uvw=v)[tuple(loc)])

def test_mul_invalid(np_rng):
    with pytest.raises(TypeError):
        Orientation.from_random(lattice='cF',rng=np_rng)*np.ones(3)

@pytest.mark.parametrize('OR',['KS','NW','GT','GT_prime','Bain','Pitsch','Burgers'])
@pytest.mark.parametrize('pole',[[0,0,1],[0,1,1],[1,1,1]])
def test_OR_plot(assert_allclose,update,res_path,tmp_path,OR,pole):
    # comparison
    # https://doi.org/10.3390/cryst13040663 (except Burgers)
    # https://doi.org/10.1016/j.actamat.2003.12.029 (Burgers)
    O = Orientation(lattice=('hP' if OR=='Burgers' else 'cF'),
                    a=2.856e-10,c=(2.8e-10*np.sqrt(8./3.) if OR=='Burgers' else None))
    poles = O.related(OR).to_frame(uvw=pole,with_symmetry=True).reshape(-1,3)
    points = util.project_equal_area(poles,'z')

    fig, ax = plt.subplots()
    ax.add_patch(plt.Circle((0,0),1, color='k',fill=False))
    ax.scatter(points[:,0],points[:,1])
    ax.set_aspect('equal', 'box')
    fname=f'{OR}-{"".join(map(str,pole))}.png'
    plt.axis('off')
    plt.savefig(tmp_path/fname)
    if update: plt.savefig(res_path/fname)
    plt.close()
    current = np.array(Image.open(tmp_path/fname))
    reference = np.array(Image.open(res_path/fname))
    assert_allclose(current,reference)

@pytest.mark.parametrize('families',[('cubic','cubic'),('cubic','hexagonal'),('triclinic','orthorhombic')])
def test_disorientation_empty(families):
    o = Orientation.from_random(family=families[0],shape=(0,))
    p = Orientation.from_random(family=families[1],shape=(0,))
    d = o.disorientation(p,return_operators=True)
    assert d.disorientation.shape == (0,) and d.operators.shape == (0,2)

@pytest.mark.parametrize('family',crystal_families)
def test_in_disorientation_FZ_table_matches_general(np_rng,family):
    o = Orientation.from_random(family=family,shape=20000,rng=np_rng)
    # conditions are formulated differently, which only matters within the numerical tolerance of the zone boundary
    assert np.sum(o.in_disorientation_FZ() != Orientation._in_disorientation_FZ_general(o.quaternion,family,family)) < 20

@pytest.mark.parametrize('family',crystal_families)
def test_in_disorientation_FZ_other(np_rng,family):
    o = Orientation.from_random(family=family,shape=100,rng=np_rng)
    for other in crystal_families:
        assert (o.in_disorientation_FZ(other) == o.in_disorientation_FZ(Orientation(family=other))).all()
        assert (o.in_disorientation_FZ(other) == o.in_disorientation_FZ(Crystal(family=other))).all()
    assert (o.in_disorientation_FZ() == o.in_disorientation_FZ(family)).all()

@pytest.mark.parametrize('families',[('cubic','hexagonal'),('hexagonal','cubic'),('cubic','tetragonal'),
                                      ('cubic','cubic'),('hexagonal','hexagonal'),('monoclinic','triclinic'),
                                      ('orthorhombic','orthorhombic')])
@pytest.mark.parametrize('shapes',[((53,),(53,)),((5,11),(11,)),((),(7,)),((0,),(0,))])
def test_disorientation_chunks(monkeypatch,np_rng,families,shapes):
    # processing in chunks (with small memory budget) must not change result
    o = Orientation.from_random(family=families[0],shape=shapes[0],rng=np_rng)
    p = Orientation.from_random(family=families[1],shape=shapes[1],rng=np_rng)
    full = o.disorientation(p,return_operators=True)
    monkeypatch.setattr(_orientation,'_DISORIENTATION_MEMORY',int(5.e4))                             # chunks of a few pairs only
    chunked = o.disorientation(p,return_operators=True)
    assert np.array_equal(full.disorientation.quaternion,chunked.disorientation.quaternion)
    assert np.array_equal(full.operators,chunked.operators)

@pytest.mark.parametrize('family,other,planes',[('cubic','cubic',14),
                                                ('hexagonal','hexagonal',14),
                                                ('tetragonal','tetragonal',10),
                                                ('orthorhombic','orthorhombic',6),
                                                ('hexagonal','tetragonal',26),
                                                ('monoclinic','triclinic',2)])
def test_disorientation_FZ_conditions(family,other,planes):
    a = Crystal(family=family)
    assert len(a.disorientation_FZ_conditions(other)[0]) == planes
    assert np.array_equal(a.disorientation_FZ_conditions(Crystal(family=other))[0],
                          a.disorientation_FZ_conditions(other)[0])

def test_disorientation_FZ_conditions_cached_readonly():
    a = Crystal(family='cubic')
    planes_1,sectors_1 = a.disorientation_FZ_conditions('hexagonal')
    planes_2,sectors_2 = Crystal(family='cubic').disorientation_FZ_conditions(
        Crystal(family='hexagonal'))
    assert planes_1 is planes_2 and sectors_1 is sectors_2
    assert not planes_1.flags.writeable and not sectors_1.flags.writeable

def test_disorientation_exhaustive_consistent_family():
    ops = Orientation(family='cubic').symmetry_operations
    with pytest.raises(ValueError, match='given together'):
        Orientation._disorientation_exhaustive('cubic',Rotation(),ops,ops)
    with pytest.raises(ValueError, match='given together'):
        Orientation._disorientation_exhaustive('cubic',Rotation(),ops,family_other='cubic')

@pytest.mark.parametrize('families',family_pairs)
def test_disorientation_in_FZ_mixed(np_rng,families):
    family_a,family_b = families
    a = Orientation.from_random(family=family_a,shape=2000,rng=np_rng)
    b = Orientation.from_random(family=family_b,shape=2000,rng=np_rng)
    d = a.disorientation(b)
    assert d.in_disorientation_FZ(family_b).all()
    q = np.where(d.quaternion[...,:1] < 0.,-d.quaternion,d.quaternion)
    tol = 1.e-9                                                                                     # zone conditions are fulfilled up to 1e-10
    if 'triclinic' not in (family_a,family_b):
        assert np.all(q[...,1]+q[...,3] >= -tol)
        if 'monoclinic' not in (family_a,family_b):
            assert np.all(q[...,1] >= -tol) and np.all(q[...,3] >= -tol)

@pytest.mark.parametrize('families,expected',[
                                               (('cubic','cubic'),62.8),
                                               (('cubic','hexagonal'),56.6),
                                               (('cubic','tetragonal'),62.8),
                                               (('cubic','orthorhombic'),62.8),
                                               (('cubic','monoclinic'),62.8),
                                               (('cubic','triclinic'),62.8),
                                               (('hexagonal','hexagonal'),93.84),
                                               (('hexagonal','tetragonal'),90.98),
                                               (('hexagonal','orthorhombic'),93.84),
                                               (('hexagonal','monoclinic'),93.84),
                                               (('hexagonal','triclinic'),93.84),
                                               (('tetragonal','tetragonal'),98.42),
                                               (('tetragonal','orthorhombic'),98.42),
                                               (('tetragonal','monoclinic'),98.42),
                                               (('tetragonal','triclinic'),98.42),
                                               (('orthorhombic','orthorhombic'),120.0),
                                               (('orthorhombic','monoclinic'),120.0),
                                               (('orthorhombic','triclinic'),120.0),
                                               (('monoclinic','monoclinic'),180.0),
                                               (('monoclinic','triclinic'),180.0),
                                               (('triclinic','triclinic'),180.0)])
def test_disorientation_FZ_maximum_angle(families,expected):
    # Maximum disorientation angles from Y. He and J.J. Jonas, J. Appl. Cryst. 41:803-807, 2008 (Table 2, Fig. 1)
    # for the symmetry groups used here. The largest angle is at a vertex of the polyhedron defined
    # by the plane conditions in Rodrigues-Frank space; 180 degrees corresponds to an unbounded polyhedron.
    from scipy.optimize import linprog
    from scipy.spatial import HalfspaceIntersection
    for fam in (families,families[::-1]):
        planes = Crystal(family=fam[0]).disorientation_FZ_conditions(fam[1])[0]
        A = np.vstack([planes[:,1:],-planes[:,1:]])                                                 # +-(n_0 + n.R) <= 1
        b = np.concatenate([1.-planes[:,0],1.+planes[:,0]])
        unbounded = any(linprog(c,A_ub=A,b_ub=b,bounds=(None,None)).status == 3
                        for c in np.vstack([np.eye(3),-np.eye(3)]))
        assert unbounded == (expected == 180.)
        if not unbounded:
            vertices = HalfspaceIntersection(np.hstack([A,-b[:,None]]),np.zeros(3)).intersections
            assert np.degrees(2.*np.arctan(np.linalg.norm(vertices,axis=1).max())) == pytest.approx(expected,abs=0.01)

@pytest.mark.parametrize('families',family_pairs+[(f,f) for f in crystal_families])
def test_in_disorientation_FZ_unique_equivalent(np_rng,families):
    P = 300
    o = Orientation(family=families[0])
    ops_a = o.symmetry_operations
    ops_b = Orientation(family=families[1]).symmetry_operations
    t = Rotation.from_random(P,rng=np_rng)
    # all equivalents; for identical families the inverse is equivalent as well
    C = (ops_a.reshape((-1,1,1))*t.reshape((1,1,P))*~ops_b.reshape((1,-1,1))).reshape((-1,P))
    if families[0] == families[1]: C = Rotation(np.concatenate([C.quaternion,(~C).quaternion]))
    inside = Orientation(C,family=families[0]).in_disorientation_FZ(families[1])
    general = Orientation._in_disorientation_FZ_general(C.quaternion,*families)
    assert np.sum(inside != general) < 0.001*inside.size

    assert (inside.sum(0) >= 1).all() and (np.sum(inside.sum(0) == 1) > 0.98*P)

    # equivalent in zone has the smallest angle of all equivalents
    q = np.abs(C.quaternion[...,0])
    assert np.allclose(np.where(inside,q,-1.).max(0),q.max(0),atol=1e-9)

    # sign of axis components
    x,z = [np.where(inside,C.quaternion[...,i],-np.inf).max(0) for i in (1,3)]
    if families[0] != families[1]:
        if not {'monoclinic','triclinic'} & set(families):
            assert (x >= -1e-9).all() and (z >= -1e-9).all()                                        # shared two-fold axes
        elif 'triclinic' not in families:
            xz = np.where(inside,C.quaternion[...,1]+C.quaternion[...,3],-np.inf).max(0)
            assert (xz >= -1e-9).all()

def test_isclose_honors_tolerances():
    o1 = Orientation.from_quaternion([1,0,0,0], family='cubic', lattice='cF')
    o2 = Orientation.from_quaternion([np.cos(0.01),np.sin(0.01),0,0], family='cubic', lattice='cF')
    assert o1.isclose(o2,atol=1.0)
