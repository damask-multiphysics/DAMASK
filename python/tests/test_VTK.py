# SPDX-License-Identifier: AGPL-3.0-or-later
import filecmp
import os
import string
import sys
import time

import numpy as np
import numpy.ma as ma
import pytest
from vtkmodules.vtkCommonCore import vtkVersion

from damask import util
from damask import VTK
from damask import Table
from damask import Colormap

@pytest.fixture
def res_path(res_path_base):
    """Directory containing testing resources."""
    return res_path_base/'VTK'

@pytest.fixture
def default():
    """Simple VTK."""
    cells = np.array([5,6,7],int)
    size  = np.array([.6,1.,.5])
    return VTK.from_image_data(cells,size)

@pytest.fixture(autouse=True)
def _patch_execution_stamp(patch_execution_stamp):
    print('patched damask.util.execution_stamp')


@pytest.mark.parametrize('cmap',[Colormap.from_predefined('cividis'),'strain'])
@pytest.mark.skipif(sys.platform == 'win32', reason='DISPLAY has no effect on Windows OS')
def test_show(default,cmap,monkeypatch):
    monkeypatch.delenv('DISPLAY',raising=False)
    default.show(colormap=cmap)

def test_imageData(np_rng,tmp_path):
    cells = np_rng.integers(5,10,3)
    size = np_rng.random(3) + 0.1
    origin = np_rng.random(3) - 0.5
    v = VTK.from_image_data(cells,size,origin)
    string = str(v)
    string = v.as_ASCII()
    v.save(tmp_path/'imageData',False)
    vtr = VTK.load(tmp_path/'imageData.vti')
    with open(tmp_path/'imageData.vtk','w') as f:
        f.write(string)
    vtk = VTK.load(tmp_path/'imageData.vtk','VTK_imageData')
    assert string == vtr.as_ASCII() == vtk.as_ASCII()

@pytest.mark.xfail(util.version(vtkVersion.GetVTKVersion()) < '9.7.0',
                   reason = 'not available in VTK < 9.7')
def test_imageData_VTKHDF(np_rng,tmp_path):
    cells = np_rng.integers(5,10,3)
    size = np_rng.random(3) + 0.1
    origin = np_rng.random(3) - 0.5
    v = VTK.from_image_data(cells,size,origin)
    v.save_VTKHDF(tmp_path/'imageData')
    vtkhdf = VTK.load(tmp_path/'imageData.vtkhdf')
    assert v.as_ASCII() == vtkhdf.as_ASCII()


def test_rectilinearGrid(np_rng,tmp_path):
    g = np.sort(np_rng.random((3,10)))
    v = VTK.from_rectilinear_grid(g)
    string = str(v)
    string = v.as_ASCII()
    v.save(tmp_path/'rectilinearGrid',False)
    vtr = VTK.load(tmp_path/'rectilinearGrid.vtr')
    with open(tmp_path/'rectilinearGrid.vtk','w') as f:
        f.write(string)
    vtk = VTK.load(tmp_path/'rectilinearGrid.vtk','VTK_rectilinearGrid')
    assert string == vtr.as_ASCII() == vtk.as_ASCII()

@pytest.mark.xfail(util.version(vtkVersion.GetVTKVersion()) < '9.7.0',
                   reason = 'not available in VTK < 9.7')
def test_rectilinearGrid_VTKHDF(np_rng,tmp_path):
    g = np.sort(np_rng.random((3,10)))
    v = VTK.from_rectilinear_grid(g)
    v.save_VTKHDF(tmp_path/'rectilinearGrid')
    vtkhdf = VTK.load(tmp_path/'rectilinearGrid.vtkhdf')
    assert v.as_ASCII() == vtkhdf.as_ASCII()


def test_polyData(np_rng,tmp_path):
    points = np_rng.random((100,3))
    v = VTK.from_poly_data(points)
    string = str(v)
    string = v.as_ASCII()
    v.save(tmp_path/'polyData',False)
    vtp = VTK.load(tmp_path/'polyData.vtp')
    with open(tmp_path/'polyData.vtk','w') as f:
        f.write(string)
    vtk = VTK.load(tmp_path/'polyData.vtk','polyData')
    assert string == vtp.as_ASCII() == vtk.as_ASCII()

@pytest.mark.xfail(util.version(vtkVersion.GetVTKVersion()) < '9.4.0',
                   reason = 'not available in VTK < 9.4')
def test_polyData_VTKHDF(np_rng,tmp_path):
    points = np_rng.random((100,3))
    v = VTK.from_poly_data(points)
    v.save_VTKHDF(tmp_path/'polyData')
    vtkhdf = VTK.load(tmp_path/'polyData.vtkhdf')
    # https://discourse.vtk.org/t/legacy-file-format-data-type-and-version/16299
    assert v.as_ASCII().replace('long','vtktypeint64') == vtkhdf.as_ASCII().replace('long','vtktypeint64')


# https://defelement.org/elements/lagrange.html
@pytest.mark.parametrize('cell_type,n_nodes',[
                                              ('VTK_hexahedron',lambda k: (k+1)**3),
                                              ('TETRA',lambda k: ((k+1)*(k+2)*(k+3))//6),
                                              ('quad',lambda k: (k+1)**2),
                                              ('VTK_TRIANGLE',lambda k: ((k+1)*(k+2))//2),
                                             ]
                        )
@pytest.mark.parametrize('order',[1,2,3,4,5])
def test_unstructuredGrid(np_rng,tmp_path,cell_type,n_nodes,order):
    n = n_nodes(order)
    nodes = np_rng.random((n,3))
    connectivity = np_rng.choice(np.arange(n),n,False).reshape(-1,n)
    v = VTK.from_unstructured_grid(nodes,connectivity,cell_type)
    string = str(v)
    string = v.as_ASCII()
    v.save(tmp_path/'unstructuredGrid',False)
    vtu = VTK.load(tmp_path/'unstructuredGrid.vtu')
    with open(tmp_path/'unstructuredGrid.vtk','w') as f:
        f.write(string)
    vtk = VTK.load(tmp_path/'unstructuredGrid.vtk','unstructuredgrid')
    assert string == vtu.as_ASCII() == vtk.as_ASCII()

@pytest.mark.xfail(util.version(vtkVersion.GetVTKVersion()) < '9.4.0',
                   reason = 'not available in VTK < 9.4')
@pytest.mark.parametrize('cell_type,n_nodes',[
                                              ('VTK_lagrange_hexa',lambda k: (k+1)**3),
                                              ('VTK_LAGRANGE_TETRAHEDRON',lambda k: ((k+1)*(k+2)*(k+3))//6),
                                              ('quadrilateral',lambda k: (k+1)**2),
                                              ('TRIANGLE',lambda k: ((k+1)*(k+2))//2),
                                             ]
                        )
@pytest.mark.parametrize('order',[1,2,3,4,5])
def test_unstructuredGrid_VTKHDF(np_rng,tmp_path,cell_type,n_nodes,order):
    n = n_nodes(order)
    nodes = np_rng.random((n,3))
    connectivity = np_rng.choice(np.arange(n),n,False).reshape(-1,n)
    v = VTK.from_unstructured_grid(nodes,connectivity,cell_type)
    v.save_VTKHDF(tmp_path/'unstructuredGrid')
    vtkhdf = VTK.load(tmp_path/'unstructuredGrid.vtkhdf')
    assert v.as_ASCII() == vtkhdf.as_ASCII()


def test_parallel_out(np_rng,tmp_path):
    points = np_rng.random((102,3))
    v = VTK.from_poly_data(points)
    fname_s = tmp_path/'single.vtp'
    fname_p = tmp_path/'parallel.vtp'
    v.save(fname_s,False)
    v.save(fname_p,True)
    for i in range(10):
        if os.path.isfile(fname_p) and filecmp.cmp(fname_s,fname_p):
            assert True
            return
        time.sleep(.5)
    assert False

def test_compress(np_rng,tmp_path):
    points = np_rng.random((102,3))
    v = VTK.from_poly_data(points)
    fname_c = tmp_path/'compressed.vtp'
    fname_p = tmp_path/'plain.vtp'
    v.save(fname_c,parallel=False,compress=False)
    v.save(fname_p,parallel=False,compress=True)
    assert VTK.load(fname_c).as_ASCII() == VTK.load(fname_p).as_ASCII()


@pytest.mark.parametrize('fname',['a','a.vtp','a.b','a.b.vtp'])
def test_filename_variations(np_rng,tmp_path,fname):
    points = np_rng.random((102,3))
    v = VTK.from_poly_data(points)
    v.save(tmp_path/fname)

@pytest.mark.parametrize('fname,dataset_type',[('a_file.vtk', None),
                                               ('a_file.vtk','vtk'),
                                               ('a_file.vtx', None)])
def test_invalid_dataset_type(tmp_path,fname,dataset_type):
    open(tmp_path/fname,'a').close()
    with pytest.raises(TypeError):
        VTK.load(tmp_path/fname,dataset_type)

def test_file_not_found():
    with pytest.raises(FileNotFoundError):
        VTK.load('/dev/null')

def test_add_extension(tmp_path,default):
    default.save(tmp_path/'default.txt',parallel=False)
    assert os.path.isfile(tmp_path/'default.txt.vti')


def test_invalid_get(default):
    with pytest.raises(KeyError):
        default.get('does_not_exist')

def test_invalid_set_shape(default):
    with pytest.raises(ValueError):
        default.set('valid',np.ones(3))

@pytest.mark.parametrize('data_type,shape',[(float,(3,)),
                                            (float,(3,3)),
                                            (float,(1,)),
                                            (int,(4,)),
                                            (str,(1,))])
@pytest.mark.parametrize('cell_centered',[True,False])
@pytest.mark.parametrize('named_components',[True,False])
def test_set_get(np_rng,default,data_type,shape,cell_centered,named_components):
    data = np.squeeze(np_rng.integers(0,100,(default.N_cells if cell_centered else default.N_points,)+shape)).astype(data_type)
    component_names = [f'comp{i}' for i in range(np.prod(shape))] if named_components and np.prod(shape) > 1 else \
                      None
    new = default.set('data',data,component_names=component_names)
    assert (np.squeeze(data.reshape(-1,np.prod(shape))) == new.get('data')).all()

@pytest.mark.parametrize('shapes',[{'scalar':(1,),'vector':(3,),'tensor':(3,3)},
                                   {'vector':(6,),'tensor':(3,3)},
                                   {'tensor':(3,3),'scalar':(1,)}])
@pytest.mark.parametrize('named_components',[True,False])
def test_set_from_table(np_rng,default,shapes,named_components):
    N = np_rng.choice([default.N_points,default.N_cells])
    data = {k:np_rng.random(N*np.prod(s)).reshape((N,-1)) for k,s in shapes.items()}
    component_names = {k:[f'comp{i}' for i in range(np.prod(s))] for k,s in shapes.items()} if named_components else \
                      None

    new = default.set_from_table(Table(shapes,np.column_stack(list(data.values()))),
                                 component_names=component_names)
    for k,s in shapes.items():
        np.squeeze(data[k]) == new.get(k)

def test_set_masked(np_rng,default):
    data = np_rng.random((5*6*7,3))
    masked = ma.MaskedArray(data,mask=data<.4,fill_value=42.)
    mask_auto = default.set('D',masked)
    mask_manual = default.set('D',np.where(masked.mask,masked.fill_value,masked))
    assert mask_manual == mask_auto

@pytest.mark.parametrize('mode',['cells','points'])
def test_delete(np_rng,default,mode):
    data = np_rng.random(default.N_cells if mode == 'cells' else default.N_points).astype(np.float32)
    v = default.set('D',data)
    assert (v.get('D') == data).all()
    assert v.delete('D') == default

@pytest.mark.parametrize('data_type,shape',[(float,(3,)),
                                            (float,(3,3)),
                                            (float,(1,)),
                                            (int,(4,)),
                                            (str,(1,))])
@pytest.mark.parametrize('N_values',[5*6*7,6*7*8])
def test_labels(np_rng,default,data_type,shape,N_values):
    data = np.squeeze(np_rng.integers(0,100,(N_values,)+shape)).astype(data_type)
    ALPHABET = np.array(list(string.ascii_lowercase + ' '))
    label = ''.join(np_rng.choice(ALPHABET, size=10))
    new = default.set(label,data)
    if N_values == default.N_points: assert label in new.labels['Point Data']
    if N_values == default.N_cells:  assert label in new.labels['Cell Data']


def test_comments(tmp_path,default):
    default.comments += ['this is a comment']
    default.save(tmp_path/'with_comments',parallel=False)
    new = VTK.load(tmp_path/'with_comments.vti')
    assert new.comments == ['this is a comment']

def test_time(tmp_path,default):
    assert default.time is None
    v = default.copy()
    v.time = 0.15
    assert v.time == 0.15
    v.save(tmp_path/'with_time',parallel=False)
    assert VTK.load(tmp_path/'with_time.vti').time == 0.15
    v.time = None
    assert v.time is None
    assert default.time is None

def test_time_set_preserved(default):
    v = default.copy()
    v.time = 0.15
    assert v.set('D',np.ones(default.N_cells)).time == 0.15
    assert 'TimeValue' in v.as_ASCII()

@pytest.mark.xfail(util.version(vtkVersion.GetVTKVersion()) < '9.7.0',
                   reason = 'not available in VTK < 9.7')
def test_time_VTKHDF(tmp_path,default):
    v = default.copy()
    v.time = 0.15
    v.save_VTKHDF(tmp_path/'with_time')
    assert VTK.load(tmp_path/'with_time.vtkhdf').time == 0.15

def test_compare_reference_polyData(assert_allclose,update,res_path):
    points=np.dstack((np.linspace(0.,1.,10),np.linspace(0.,2.,10),np.linspace(-1.,1.,10))).squeeze()
    polyData = VTK.from_poly_data(points).set('coordinates',points)
    if update:
        polyData.save(res_path/'polyData')
    else:
        reference = VTK.load(res_path/'polyData.vtp')
        assert polyData.as_ASCII() == reference.as_ASCII()
        assert_allclose(polyData.get('coordinates'),points)

def test_compare_reference_rectilinearGrid(assert_allclose,update,res_path):
    g = [np.arange(n)**2. for n in [4,5,6]]
    coords = np.stack(np.meshgrid(*g,indexing='ij'),axis=-1)
    c = coords[:-1,:-1,:-1,:].reshape(-1,3,order='F')
    n = coords[:,:,:,:].reshape(-1,3,order='F')
    rectilinearGrid = VTK.from_rectilinear_grid(g) \
                    .set('cell',np.ascontiguousarray(c)) \
                    .set('node',np.ascontiguousarray(n))
    if update:
        rectilinearGrid.save(res_path/'rectilinearGrid')
    else:
        reference = VTK.load(res_path/'rectilinearGrid.vtr')
        assert rectilinearGrid.as_ASCII() == reference.as_ASCII()
        assert_allclose(rectilinearGrid.get('cell'),c)

def test_set_preserves_comments_info(default):
    v = default.set('f', np.ones(default.N_points), info='HELLO')
    assert any('HELLO' in c for c in v.comments)
