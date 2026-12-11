# SPDX-License-Identifier: AGPL-3.0-or-later
import warnings
from typing import Literal, NamedTuple, Sequence, Union, TypeVar, overload

import numpy as np
import numpy.typing as npt

from . import Crystal, Rotation, tensor, util
from ._typehints import (BravaisLattice, CrystalFamily, FloatSequence, IntSequence,
                         RNGLike, SeedLike, ShapeLike)


MyType = TypeVar('MyType', bound='Orientation')

class DisorientationTuple(NamedTuple):
    disorientation: 'Orientation'
    operators: npt.NDArray[np.integer]


class AverageTuple(NamedTuple):
    average: 'Orientation'
    cloud: 'Orientation'


class ToSSTTuple(NamedTuple):
    vector_sst: npt.NDArray[np.floating]
    operator: npt.NDArray[np.integer]


# Temp-array memory limit (bytes) for disorientation; chunked to keep peak memory ~1 GB
_DISORIENTATION_MEMORY = int(0.7e9)


class Orientation(Rotation,Crystal):
    """
    Representation of crystallographic orientation as combination of rotation and either crystal family or Bravais lattice.

    The crystal family is one of:

    - triclinic
    - monoclinic
    - orthorhombic
    - tetragonal
    - hexagonal
    - cubic

    and enables symmetry-related operations such as
    :func:`equivalent`, :func:`reduced` :func:`disorientation`,
    :func:`IPF_color`, or :func:`to_SST`.

    The Bravais lattice is given in the Pearson notation:

    - triclinic
       - aP : primitive

    - monoclinic
       - mP : primitive
       - mS : base-centered

    - orthorhombic
       - oP : primitive
       - oS : base-centered
       - oI : body-centered
       - oF : face-centered

    - tetragonal
       - tP : primitive
       - tI : body-centered

    - hexagonal
       - hP : primitive

    - cubic
       - cP : primitive
       - cI : body-centered
       - cF : face-centered

    and inherits the corresponding crystal family.
    Specifying a Bravais lattice, compared to just the crystal family,
    extends the functionality of Orientation objects to include operations
    such as :func:`Schmid`, :func:`related`, or :func:`to_frame` that
    require a lattice type and its parameters.

    Examples
    --------
    An array of 3 x 5 random orientations reduced to the fundamental zone of tetragonal symmetry:

    >>> import damask
    >>> o=damask.Orientation.from_random(shape=(3,5),family='tetragonal').reduced
    """

    def __init__(self,
                 rotation: FloatSequence | Rotation = np.array([1.,0.,0.,0.]),
                 *,
                 family: CrystalFamily | None = None,
                 lattice: BravaisLattice | None = None,
                 a: float | None = None, b: float | None = None, c: float | None = None,
                 alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                 degrees: bool = False):
        """
        New orientation.

        Parameters
        ----------
        rotation : list, numpy.ndarray, or Rotation, optional
            Unit quaternion in positive real hemisphere.
            Use .from_quaternion to perform a sanity check.
            Defaults to no rotation.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.
        """
        Rotation.__init__(self,rotation)
        Crystal.__init__(self,
                         family=family, lattice=lattice,
                         a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                         degrees=degrees)


    def __repr__(self) -> str:
        """
        Return repr(self).

        Give unambiguous representation.
        """
        return util.srepr([Crystal.__repr__(self),
                           Rotation.__repr__(self)])


    def __eq__(self,                                                                                # type: ignore[override]
               other: object) -> npt.NDArray[np.bool_]:
        """
        Return self==other.

        Test equality of other.

        Parameters
        ----------
        other : Orientation
            Orientation to check for equality.

        Returns
        -------
        equal : numpy.ndarray
            Whether both arguments are equal.
        """
        if isinstance(other, Orientation):
            if self.family == other.family and self.lattice == other.lattice and self.parameters == other.parameters:
                q = self.disorientation(other).quaternion
                return np.all(q[...,1:] == 0, axis=-1) & (q[...,0] > 0)
            else:
                return np.zeros(self.misorientation(other).shape,dtype=bool)
        else:
            return NotImplemented


    def __ne__(self,                                                                                # type: ignore[override]
               other: object) -> npt.NDArray[np.bool_]:
        """
        Return self!=other.

        Test inequality of other.

        Parameters
        ----------
        other : Orientation
            Orientation to check for equality.
        """
        return np.logical_not(self==other) if isinstance(other, Orientation) else NotImplemented


    def isclose(self: MyType,
                other: MyType,
                atol: float = 1.e-7) -> npt.NDArray[np.bool_]:
        """
        Report where disorientation angle to other Orientation is below a threshold.

        Parameters
        ----------
        other : Orientation
            Orientation to compare against.
        atol : float, optional
            Absolute tolerance of equality in radians.

        Returns
        -------
        mask : numpy.ndarray of bool, shape (self.shape)
            Mask indicating where corresponding orientations are close.
        """
        if self.family == other.family and self.lattice == other.lattice and self.parameters == other.parameters:
            return self.disorientation_angle(other) <= atol
        else:
            return np.zeros(self.misorientation(other).shape,dtype=bool)


    def __mul__(self: MyType,
                other: Union[Rotation, 'Orientation']) -> MyType:
        """
        Return self*other.

        Compose with other.

        Parameters
        ----------
        other : Rotation or Orientation, shape (self.shape)
            Object for composition.
            Compatible innermost dimensions will blend.

        Returns
        -------
        composition : Orientation
            Compound rotation self*other, i.e. first other then self rotation.
        """
        if not isinstance(other, (Orientation,Rotation)):
            raise TypeError('use "O@b", i.e. matmul, to apply Orientation "O" to object "b"')
        return self.copy(Rotation(self.quaternion)*Rotation(other.quaternion))


    @classmethod
    def from_quaternion(cls,
                        q: Sequence[FloatSequence] | npt.NDArray[np.floating],
                        accept_homomorph: bool = False,
                        normalize: bool = False,
                        P: Literal[1, -1] = -1,
                        *,
                        family: CrystalFamily | None = None,
                        lattice: BravaisLattice | None = None,
                        a: float | None = None, b: float | None = None, c: float | None = None,
                        alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                        degrees: bool = False) -> 'Orientation':
        """
        Initialize from quaternion.

        Parameters
        ----------
        q : numpy.ndarray, shape (...,4)
            Unit quaternion (q_0, q_1, q_2, q_3) in positive real hemisphere, i.e. ǀqǀ = 1 and q_0 ≥ 0.
        accept_homomorph : bool, optional
            Allow homomorphic variants, i.e. q_0 < 0 (negative real hemisphere).
            Defaults to False.
        normalize : bool, optional
            Allow ǀqǀ ≠ 1. Defaults to False.
        P : int ∈ {-1,1}, optional
            Sign convention. Defaults to -1.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given quaternion.
        """
        return cls(Rotation.from_quaternion(q,accept_homomorph,normalize,P),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_Euler_angles(cls,
                          phi: npt.NDArray[np.floating],
                          degrees: bool = False,
                          *,
                          family: CrystalFamily | None = None,
                          lattice: BravaisLattice | None = None,
                          a: float | None = None, b: float | None = None, c: float | None = None,
                          alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                          ) -> 'Orientation':
        """
        Initialize from Bunge Euler angles.

        Parameters
        ----------
        phi : numpy.ndarray, shape (...,3)
            Euler angles (φ_1 ∈ [0,2π], ϕ ∈ [0,π], φ_2 ∈ [0,2π])
            or (φ_1 ∈ [0,360], ϕ ∈ [0,180], φ_2 ∈ [0,360]) if degrees == True.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given Bunge Euler angles.

        Notes
        -----
        Bunge Euler angles correspond to a rotation axis sequence of z–x'–z''.
        """
        return cls(Rotation.from_Euler_angles(phi,degrees),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_axis_angle(cls,
                        n_omega: npt.NDArray[np.floating],
                        degrees: bool = False,
                        normalize: bool = False,
                        P: Literal[1, -1] = -1,
                        *,
                        family: CrystalFamily | None = None,
                        lattice: BravaisLattice | None = None,
                        a: float | None = None, b: float | None = None, c: float | None = None,
                        alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                        ) -> 'Orientation':
        """
        Initialize from axis–angle pair.

        Parameters
        ----------
        n_omega : numpy.ndarray, shape (...,4)
            Axis and angle (n_1, n_2, n_3, ω) with ǀnǀ = 1 and ω ∈ [0,π]
            or ω ∈ [0,180] if degrees == True.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.
        normalize : bool, optional
            Allow ǀnǀ ≠ 1. Defaults to False.
        P : int ∈ {-1,1}, optional
            Sign convention. Defaults to -1.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given axis-angle pair.
        """
        return cls(Rotation.from_axis_angle(n_omega,degrees,normalize,P),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_basis(cls,
                   basis: npt.NDArray[np.floating],
                   orthonormal: bool = True,
                   reciprocal: bool = False,
                   *,
                   family: CrystalFamily | None = None,
                   lattice: BravaisLattice | None = None,
                   a: float | None = None, b: float | None = None, c: float | None = None,
                   alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                   degrees: bool = False) -> 'Orientation':
        """
        Initialize from basis vector triplet.

        Parameters
        ----------
        basis : numpy.ndarray, shape (...,3,3)
            Three three-dimensional basis vectors.
        orthonormal : bool, optional
            Basis is strictly orthonormal, i.e. is free of stretch components. Defaults to True.
        reciprocal : bool, optional
            Basis vectors are given in reciprocal (instead of real) space. Defaults to False.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given basis.
        """
        return cls(Rotation.from_basis(basis,orthonormal,reciprocal),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_matrix(cls,
                    R: npt.NDArray[np.floating],
                    normalize: bool = False,
                    *,
                    family: CrystalFamily | None = None,
                    lattice: BravaisLattice | None = None,
                    a: float | None = None, b: float | None = None, c: float | None = None,
                    alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                    degrees: bool = False) -> 'Orientation':
        """
        Initialize from rotation matrix.

        Parameters
        ----------
        R : numpy.ndarray, shape (...,3,3)
            Rotation matrix with det(R) = 1 and R.T ∙ R = I.
        normalize : bool, optional
            Rescales rotation matrix to unit determinant. Defaults to False.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given rotation matrix.
        """
        return cls(Rotation.from_matrix(R,normalize),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_parallel(cls,
                      source: npt.NDArray[np.floating],
                      target: npt.NDArray[np.floating],
                      active: bool = False,
                      *,
                      family: CrystalFamily | None = None,
                      lattice: BravaisLattice | None = None,
                      a: float | None = None, b: float | None = None, c: float | None = None,
                      alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                      degrees: bool = False) -> 'Orientation':
        """
        Initialize from pairs of two orthogonal basis vectors.

        Parameters
        ----------
        source : numpy.ndarray, shape (...,2,3)
            First and second three-dimensional vector of orthogonal source basis.
        target : numpy.ndarray, shape (...,2,3)
            Corresponding three-dimensional vectors of target basis.
        active : bool, optional
            Consider rotations as active, i.e. return (B^-1⋅A) instead of (B⋅A^-1).
            Defaults to False.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given basis vectors.

        Notes
        -----
        If rotations $A = [s_1,s_2,s_1 × s_2]^T$ and B = $[t_1,t_2,t_1 × t_2]^T$
        are considered "active", the resulting rotation will be $B^{-1}⋅A$ instead
        of the default result $B⋅A^{-1}$.
        """
        return cls(Rotation.from_parallel(source,target,active),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_Rodrigues_vector(cls,
                              rho: npt.NDArray[np.floating],
                              normalize: bool = False,
                              P: Literal[1, -1] = -1,
                              *,
                              family: CrystalFamily | None = None,
                              lattice: BravaisLattice | None = None,
                              a: float | None = None, b: float | None = None, c: float | None = None,
                              alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                              degrees: bool = False) -> 'Orientation':
        """
        Initialize from Rodrigues–Frank vector (with angle separated from axis).

        Parameters
        ----------
        rho : numpy.ndarray, shape (...,4)
            Rodrigues–Frank vector (n_1, n_2, n_3, tan(ω/2)) with ǀnǀ = 1  and ω ∈ [0,π].
        normalize : bool, optional
            Allow ǀnǀ ≠ 1. Defaults to False.
        P : int ∈ {-1,1}, optional
            Sign convention. Defaults to -1.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given Rodrigues–Frank vector.
        """
        return cls(Rotation.from_Rodrigues_vector(rho,normalize,P),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_homochoric(cls,
                        h: npt.NDArray[np.floating],
                        P: Literal[1, -1] = -1,
                        *,
                        family: CrystalFamily | None = None,
                        lattice: BravaisLattice | None = None,
                        a: float | None = None, b: float | None = None, c: float | None = None,
                        alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                        degrees: bool = False) -> 'Orientation':
        """
        Initialize from homochoric vector.

        Parameters
        ----------
        h : numpy.ndarray, shape (...,3)
            Homochoric vector (h_1, h_2, h_3) with ǀhǀ < (3π/4)^(1/3).
        P : int ∈ {-1,1}, optional
            Sign convention. Defaults to -1.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given homochoric vector.
        """
        return cls(Rotation.from_homochoric(h,P),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_cubochoric(cls,
                        x: npt.NDArray[np.floating],
                        P: Literal[1, -1] = -1,
                        *,
                        family: CrystalFamily | None = None,
                        lattice: BravaisLattice | None = None,
                        a: float | None = None, b: float | None = None, c: float | None = None,
                        alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                        degrees: bool = False) -> 'Orientation':
        """
        Initialize from cubochoric vector.

        Parameters
        ----------
        x : numpy.ndarray, shape (...,3)
            Cubochoric vector (x_1, x_2, x_3) with max(x_i) < 1/2 π^(2/3).
        P : int ∈ {-1,1}, optional
            Sign convention. Defaults to -1.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the given cubochoric vector.
        """
        return cls(Rotation.from_cubochoric(x,P),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_random(cls,
                    shape: ShapeLike | None = None,
                    rng: RNGLike | SeedLike | None = None,
                    *,
                    family: CrystalFamily | None = None,
                    lattice: BravaisLattice | None = None,
                    a: float | None = None, b: float | None = None, c: float | None = None,
                    alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                    degrees: bool = False) -> 'Orientation':
        """
        Initialize with samples from a uniform distribution.

        Parameters
        ----------
        shape : (sequence of) int, optional
            Output shape. Defaults to None, which gives a scalar.
        rng : numpy.random.Generator, optional
            Pseudorandom number generator state. When rng is None, a new
            numpy.random.Generator is created using entropy from the operating
            system. Types other than numpy.random.Generator are passed to
            numpy.random.default_rng to instantiate a ``Generator``.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Random orientation of given shape.
        """
        return cls(Rotation.from_random(shape,rng),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_ODF(cls,
                 weights: npt.NDArray[np.floating],
                 phi: npt.NDArray[np.floating],
                 shape: ShapeLike | None = None,
                 degrees: bool = False,
                 fractions: bool = True,
                 rng: RNGLike | SeedLike | None = None,
                 *,
                 family: CrystalFamily | None = None,
                 lattice: BravaisLattice | None = None,
                 a: float | None = None, b: float | None = None, c: float | None = None,
                 alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                 ) -> 'Orientation':
        """
        Initialize with samples from a binned orientation distribution function (ODF).

        Parameters
        ----------
        weights : numpy.ndarray, shape (n)
            Texture intensity values (probability density or volume fraction) at Euler space grid points.
        phi : numpy.ndarray, shape (n,3)
            Grid coordinates in Euler space at which weights are defined.
        shape : (sequence of) int, optional
            Output shape. Defaults to None, which gives a scalar.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.
        fractions : bool, optional
            ODF values correspond to volume fractions, not probability densities.
            Defaults to True.
        rng : numpy.random.Generator, optional
            Pseudorandom number generator state. When rng is None, a new
            numpy.random.Generator is created using entropy from the operating
            system. Types other than numpy.random.Generator are passed to
            numpy.random.default_rng to instantiate a ``Generator``.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.

        Returns
        -------
        new : damask.Orientation
            Orientation sampled from given ODF.

        Notes
        -----
        Due to the distortion of Euler space in the vicinity of ϕ = 0,
        probability densities, p, defined on grid points with ϕ = 0 will never
        result in reconstructed orientations as their dV/V = p dγ = p × 0.
        Hence, it is recommended to transform any such dataset to a
        cell-centered variant, which avoids grid points at ϕ = 0.

        References
        ----------
        P. Eisenlohr and F. Roters, Computational Materials Science 42(4):670-678, 2008
        https://doi.org/10.1016/j.commatsci.2007.09.015
        """
        return cls(Rotation.from_ODF(weights,phi,shape,degrees,fractions,rng),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_spherical_component(cls,
                                 center: Union[Rotation, 'Orientation'],
                                 sigma: float,
                                 shape: ShapeLike | None = None,
                                 degrees: bool = False,
                                 rng: RNGLike | SeedLike | None = None,
                                 *,
                                 family: CrystalFamily | None = None,
                                 lattice: BravaisLattice | None = None,
                                 a: float | None = None, b: float | None = None, c: float | None = None,
                                 alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                                 ) -> 'Orientation':
        """
        Initialize with samples from a Gaussian distribution around a given center.

        Parameters
        ----------
        center : Rotation or Orientation
            Central rotation.
        sigma : float
            Standard deviation of (Gaussian) misorientation distribution.
        shape : (sequence of) int, optional
            Output shape. Defaults to None, which gives a scalar.
        degrees : bool, optional
            Standard deviation is given in degrees. Defaults to False.
        rng : numpy.random.Generator, optional
            Pseudorandom number generator state. When rng is None, a new
            numpy.random.Generator is created using entropy from the operating
            system. Types other than numpy.random.Generator are passed to
            numpy.random.default_rng to instantiate a ``Generator``.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.

        Returns
        -------
        new : damask.Orientation
            Orientation sampled from normal distribution around a center.
        """
        return cls(Rotation.from_spherical_component(center,sigma,shape,degrees,rng),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_fiber_component(cls,
                             crystal: IntSequence,
                             sample: IntSequence,
                             sigma: float = 0.,
                             shape: ShapeLike | None = None,
                             degrees: bool = False,
                             rng: RNGLike | SeedLike | None = None,
                             *,
                             family: CrystalFamily | None = None,
                             lattice: BravaisLattice | None = None,
                             a: float | None = None, b: float | None = None, c: float | None = None,
                             alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                             ) -> 'Orientation':
        """
        Initialize with samples from a Gaussian distribution around a given direction.

        Parameters
        ----------
        crystal : numpy.ndarray, shape (2)
            Polar coordinates (polar angle θ from [0 0 1], azimuthal angle φ from [1 0 0])
            of fiber direction in crystal frame.
        sample : numpy.ndarray, shape (2)
            Polar coordinates (polar angle θ from z, azimuthal angle φ from x)
            of fiber direction in sample frame.
        sigma : float, optional
            Standard deviation of (Gaussian) misorientation distribution.
            Defaults to 0.
        shape : (sequence of) int, optional
            Output shape. Defaults to None, which gives a scalar.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.
        rng : numpy.random.Generator, optional
            Pseudorandom number generator state. When rng is None, a new
            numpy.random.Generator is created using entropy from the operating
            system. Types other than numpy.random.Generator are passed to
            numpy.random.default_rng to instantiate a ``Generator``.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.

        Returns
        -------
        new : damask.Orientation
            Orientation sampled from normal distribution around a direction.

        Notes
        -----
        The crystal direction for (θ=0,φ=0) is [0 0 1];
        the sample direction for (θ=0,φ=0) is z.

        Polar coordinates follow the ISO 80000-2:2019 convention
        typically used in physics.
        See https://en.wikipedia.org/wiki/Spherical_coordinate_system.

        Ranges 0≤θ≤π and 0≤φ≤2π give a unique set of coordinates.

        The value for sigma should be selected small enough such that
        sampling from a normal distribution does not result in values
        larger than the maximum disorientation of the crystal family.
        The maximum disorientation angle d_max is 62.80°, 93.84°,
        98.43°, and 120° for cubic, hexagonal, tetragonal, and
        orthorhombic crystal families, respectively.
        A typically safe value is σ = d_max/5.

        References
        ----------
        A. Heinz and P. Neumann, Acta Crystallographica Section A 47:780-789, 1991
        https://doi.org/10.1107/S0108767391006864
        """
        return cls(Rotation.from_fiber_component(crystal,sample,sigma,shape,degrees,rng),
                   family=family,lattice=lattice,
                   a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                   degrees=degrees)

    @classmethod
    def from_directions(cls,
                        uvw: IntSequence,
                        hkl: IntSequence,
                        *,
                        family: CrystalFamily | None = None,
                        lattice: BravaisLattice | None = None,
                        a: float | None = None, b: float | None = None, c: float | None = None,
                        alpha: float | None = None, beta: float | None = None, gamma: float | None = None,
                        degrees: bool = False) -> 'Orientation':
        """
        Initialize orientation object from the crystallographic direction and plane parallel to lab x and z, respectively.

        Parameters
        ----------
        uvw : numpy.ndarray, shape (...,3)
            Lattice direction as Miller indices aligned with lab frame x-direction.
        hkl : numpy.ndarray, shape (...,3)
            Lattice plane normal as Miller indices aligned with lab frame z-direction.
        family : {'triclinic', 'monoclinic', 'orthorhombic', 'tetragonal', 'hexagonal', 'cubic'}, optional
            Name of the crystal family.
            Will be inferred if 'lattice' is given.
        lattice : {'aP', 'mP', 'mS', 'oP', 'oS', 'oI', 'oF', 'tP', 'tI', 'hP', 'cP', 'cI', 'cF'}, optional
            Name of the Bravais lattice in Pearson notation.
        a : float, optional
            Length of lattice parameter 'a'.
        b : float, optional
            Length of lattice parameter 'b'.
        c : float, optional
            Length of lattice parameter 'c'.
        alpha : float, optional
            Angle between b and c lattice basis.
        beta : float, optional
            Angle between c and a lattice basis.
        gamma : float, optional
            Angle between a and b lattice basis.
        degrees : bool, optional
            Angles are given in degrees. Defaults to False.

        Returns
        -------
        new : damask.Orientation
            Orientation representing the relationship between direction and plane
            and lab x- and z-direction.
        """
        o = cls(rotation=[1,0,0,0],
                family=family,lattice=lattice,
                a=a,b=b,c=c, alpha=alpha,beta=beta,gamma=gamma,
                degrees=degrees)
        x = o.to_frame(uvw=uvw)
        z = o.to_frame(hkl=hkl)
        om = np.stack([x,np.cross(z,x),z],axis=-2)
        return o.copy(Rotation.from_matrix(tensor.transpose(om/np.linalg.norm(om,axis=-1,keepdims=True))))


    @property
    def equivalent(self: MyType) -> MyType:
        """
        Orientations that are symmetrically equivalent.

        One dimension (length corresponds to number of symmetrically equivalent orientations)
        is added to the left of the Rotation array.
        """
        sym_ops = self.symmetry_operations
        o = sym_ops.broadcast_to(sym_ops.shape+self.shape,mode='right')
        return self.copy(o*Rotation(self.quaternion).broadcast_to(o.shape,mode='left'))


    @property
    def reduced(self: MyType) -> MyType:
        """Select symmetrically equivalent orientation that falls into fundamental zone according to symmetry."""
        eq   = self.equivalent
        ok   = eq.in_FZ
        ok  &= np.cumsum(ok,axis=0) == 1
        loc  = np.where(ok)
        sort = 0 if len(loc) == 1 else np.lexsort(loc[:0:-1])
        return eq[ok][sort].reshape(self.shape)


    @property
    def in_FZ(self) -> np.bool_ | npt.NDArray[np.bool_]:
        """
        Check whether orientation falls into fundamental zone (FZ) of own symmetry.

        Returns
        -------
        in : numpy.ndarray of bool, shape (self.shape)
            Whether rotation falls into FZ.

        Notes
        -----
        Fundamental zones in Rodrigues space are point-symmetric around origin.

        References
        ----------
        A. Heinz and P. Neumann, Acta Crystallographica Section A 47:780-789, 1991
        https://doi.org/10.1107/S0108767391006864
        """
        # The Rodrigues-Frank vector is undefined (inf or nan) for rotation angles of 180 degrees,
        # i.e. q_0 = 0. Therefore, all inequalities of the fundamental zone are multiplied
        # by q_0 >= 0 and evaluated for the quaternion components directly.
        q   = self.copy()._canonical().quaternion
        q_0 = q[...,:1]
        a   = np.abs(q[...,1:])*(1.-1.e-9)

        match self.family:
            case 'cubic':
                return (np.all((np.sqrt(2)-1.)*q_0 >= a,axis=-1) &
                        (q_0[...,0] >= np.sum(a,axis=-1))).astype(bool)
            case 'hexagonal':
                return (np.all(q_0 >= a,axis=-1) &
                        (2.*q_0[...,0] >= np.sqrt(3)*a[...,0] + a[...,1]) &
                        (2.*q_0[...,0] >= np.sqrt(3)*a[...,1] + a[...,0]) &
                        (2.*q_0[...,0] >= np.sqrt(3)*q_0[...,0] + a[...,2])).astype(bool)
            case 'tetragonal':
                return (np.all(q_0 >= a[...,:2],axis=-1) &
                        (np.sqrt(2)*q_0[...,0] >= a[...,0] + a[...,1]) &
                        (np.sqrt(2)*q_0[...,0] >= a[...,2] + q_0[...,0])).astype(bool)
            case 'orthorhombic':
                return np.all(q_0 >= a,axis=-1).astype(bool)
            case 'monoclinic':
                return (q_0[...,0] >= a[...,1]).astype(bool)
            case 'triclinic':
                return np.ones(q_0.shape[:-1]).astype(bool)


    def in_disorientation_FZ(self,
                             other: Union[Crystal,CrystalFamily,None] = None,
                             ) -> np.bool_ | npt.NDArray[np.bool_]:
        """
        Check whether orientation falls into fundamental zone (FZ) of disorientations.

        Parameters
        ----------
        other : Crystal or str, optional
            Crystal (including Orientation) or crystal family of the second crystal.
            Only the crystal family of other is used.
            Defaults to the crystal family of self.

        Returns
        -------
        in : numpy.ndarray of bool, shape (self.shape)
            Whether rotation falls into disorientation FZ (also valid for 180 degree rotations).

        Notes
        -----
        The orientation is interpreted as rotation in the crystal frame of self (first crystal).
        The zone covers the rotations with the smallest angle among all symmetrically equivalent ones,
        with a unique axis selected among those that are related by symmetry operations
        common to both crystals. For identical families, the inverse (exchange of the crystals)
        is equivalent as well and the zone is the conventional one, where the standard stereographic
        triangle of the family restricts the rotation axis.
        For different families, the equivalent with largest x + z component is selected,
        which gives x >= 0 and z >= 0 if both families share the three two-fold axes.
        The plane conditions are those of He and Jonas: one pair of planes for each pair of symmetry
        operations of the two crystals, which bound a convex polyhedron in Rodrigues-Frank space.
        The zone is unbounded (maximum angle of 180 degrees) if the shared symmetry is too low.

        References
        ----------
        A. Heinz and P. Neumann, Acta Crystallographica Section A 47:780-789, 1991
        https://doi.org/10.1107/S0108767391006864

        Y. He and J.J. Jonas, Journal of Applied Crystallography 41:803-807, 2008
        https://doi.org/10.1107/S0021889808016373
        """
        q = self.copy()._canonical().quaternion
        if other is None:
            family_other = self.family
        elif isinstance(other, Crystal):
            family_other = other.family
        else:
            family_other = other
        if family_other != self.family:
            return Orientation._in_disorientation_FZ_general(q,self.family,family_other)
        return self._in_disorientation_FZ_same_family(q)


    def _in_disorientation_FZ_same_family(self,
                                          q: npt.NDArray[np.floating]) -> npt.NDArray[np.bool_]:
        """
        Check whether rotations fall into the own disorientation fundamental zone.

        Parameters
        ----------
        q : numpy.ndarray, shape (...,4)
            Rotations in canonical form (positive real hemisphere)
            in the crystal frame of the first crystal.

        Returns
        -------
        in : numpy.ndarray of bool, shape (...)
            Whether rotation falls into disorientation FZ.
        """
        # Table of conditions (equivalent to the general conditions, but faster).
        q_0 = q[...,0]
        v   = q[...,1:]

        def larger_or_equal(v,c,q_0):
            # atol is multiplied by q_0 since quaternion components are used instead of rho = v/q_0
            # np.isclose is avoided here since it cannot handle infinite lower bounds.
            return np.all([(np.abs(c[i]-v[...,i]) <= 1.e-8*q_0 + 1.e-5*np.abs(v[...,i]))
                           | (v[...,i] > c[i])
                           for i in range(3)],axis=0).astype(bool)

        match self.family:
            case 'cubic':
                c = [v[...,1],            v[...,2], 0.]
            case 'hexagonal':
                c = [v[...,1]*np.sqrt(3), 0.,       0.]
            case 'tetragonal':
                c = [v[...,1],            0.,       0.]
            case 'orthorhombic':
                c = [0.,                  0.,       0.]
            case 'monoclinic':
                c = [-np.inf,             0.,       0.]
            case 'triclinic':
                # half space since rotation and its inverse are equivalent
                return (np.sum(v,axis=-1)/np.sqrt(3.)
                        >= -(1.e-8*q_0 + 1.e-5*np.linalg.norm(v,axis=-1))).astype(bool)
        return larger_or_equal(v,c,q_0) & self.in_FZ


    @staticmethod
    def _in_disorientation_FZ_general(q: npt.NDArray[np.floating],
                                      family_self: CrystalFamily,
                                      family_other: CrystalFamily) -> npt.NDArray[np.bool_]:
        """
        Check whether rotations fall into the disorientation FZ of two crystal families.

        Parameters
        ----------
        q : numpy.ndarray, shape (...,4)
            Rotations in canonical form (positive real hemisphere)
            in the crystal frame of the first crystal.
        family_self, family_other : str
            Crystal family of the first (self) and second (other) crystal.

        Returns
        -------
        in : numpy.ndarray of bool, shape (...)
            Whether rotation falls into disorientation FZ.
        """
        planes,sectors = Crystal(family=family_self).disorientation_FZ_conditions(family_other)

        q_0 = q[...,:1]
        v   = q[...,1:]

        smallest_angle = np.all(np.einsum('...i,ki->...k',q,planes)*(1.-1.e-9) <= q_0,axis=-1)
        # tolerance (unit quaternion) only covers numerical noise,
        # such that rotations on a boundary are not lost
        unique_axis    = np.all(np.einsum('...i,ki->...k',v,sectors) >= -1.e-10,axis=-1)

        return (smallest_angle & unique_axis).astype(bool)


    @overload
    def disorientation(self: MyType, other: MyType,
                       return_operators: Literal[False] = False) -> MyType:
        ...
    @overload
    def disorientation(self: MyType, other: MyType,
                       return_operators: Literal[True] = True) -> DisorientationTuple:
        ...
    def disorientation(self: MyType,
                       other: MyType,
                       return_operators: bool = False) -> MyType |  DisorientationTuple:
        """
        Calculate disorientation between self and given other orientation.

        Parameters
        ----------
        other : Orientation
            Orientation to which the disorientation is computed.
            Compatible innermost dimensions will blend.
        return_operators : bool, optional
            Return index pair of symmetrically equivalent orientations
            that result in misorientation falling into disorientation FZ
            (or, for differing crystal families, that have the smallest angle).
            Defaults to False.

        Returns
        -------
        disorientation : Orientation
            Disorientation between self and other.
        operators : numpy.ndarray of int, shape (...,2), conditional
            Index pair of symmetrically equivalent orientations
            that result in misorientation falling into disorientation FZ
            (or, for differing crystal families, that have the smallest angle).

        Notes
        -----
        For orientations of the same crystal family, the result is the
        equivalent misorientation that falls into the disorientation fundamental zone
        (or its inverse).

        For orientations of different crystal families (e.g. cubic and hexagonal),
        the symmetry operations of both crystals are applied, i.e. N_self x N_other
        equivalent misorientations are considered. The disorientation is the one
        with the smallest rotation angle and is expressed in the crystal frame of
        self, i.e. the result has the crystal family (and lattice) of self:
        (S_i*self)*(S_j*other)^-1 for symmetry operations S_i of self and S_j of other.
        Exchanging self and other is not a symmetry in this case. Thus,
        a.disorientation(b) and b.disorientation(a) have the same angle
        but are generally not the inverse of each other.
        Among equivalents of the same smallest angle, the one that falls into the
        disorientation fundamental zone for the pair of families is returned (see :meth:`in_disorientation_FZ`).

        Large sets of orientation pairs are processed in chunks to limit the temporary
        memory demand to a peak of roughly 1 GB (the exhaustive search for different crystal
        families needs more than 10 kB per pair).

        References
        ----------
        A. Heinz and P. Neumann, Acta Crystallographica Section A 47:780-789, 1991
        https://doi.org/10.1107/S0108767391006864

        Y. He and J.J. Jonas, Journal of Applied Crystallography 41:803-807, 2008
        https://doi.org/10.1107/S0021889808016373

        Examples
        --------
        Disorientation between two specific orientations of hexagonal symmetry:

        >>> import damask
        >>> a = damask.Orientation.from_Euler_angles(phi=[123,32,21],degrees=True,family='hexagonal')
        >>> b = damask.Orientation.from_Euler_angles(phi=[104,11,87],degrees=True,family='hexagonal')
        >>> a.disorientation(other=b)
        Crystal family: hexagonal
        array((0.976478  ,     0.18880082,  0.01784483,  0.10259889))

        Plot a sample from the Mackenzie distribution.

        >>> import matplotlib.pyplot as plt
        >>> import damask
        >>> N = 10000
        >>> a = damask.Orientation.from_random(shape=N,family='cubic')
        >>> b = damask.Orientation.from_random(shape=N,family='cubic')
        >>> n,omega = a.disorientation(other=b).as_axis_angle(degrees=True,pair=True)
        >>> plt.hist(omega,25)
        (...)
        >>> plt.show(block=False)
        """
        same_family = self.family == other.family
        ops_self = self.symmetry_operations
        ops_other = ops_self if same_family else other.symmetry_operations
        r = self*~other
        shape = r.shape
        n = int(np.prod(shape))

        # Temporary memory (bytes) per pair: about 400 per operator for the shortcut and
        # a base load plus about 60 per pair of operators for the exhaustive search.
        per_pair = (400*len(ops_self) if same_family
                    else 1600 + 60*len(ops_self)*len(ops_other))
        size = max(1,_DISORIENTATION_MEMORY//per_pair)

        quat      = np.empty((n,4))
        operators = np.empty((n,2),dtype=int)
        r = r.reshape((n,))
        for start in range(0,n,size):
            chunk = slice(start,start+size)
            if same_family:
                quat[chunk],operators[chunk] = self._disorientation_shortcut(
                    self.family,~r[chunk],ops_self)
            else:
                quat[chunk],operators[chunk] = self._disorientation_exhaustive(
                    self.family,r[chunk],ops_self,ops_other,other.family)
        quaternion,index = quat.reshape(shape+(4,)),operators.reshape(shape+(2,))

        return DisorientationTuple(self.copy(rotation=quaternion),index) if return_operators else \
               self.copy(rotation=quaternion)


    @staticmethod
    def _disorientation_shortcut(family_self: CrystalFamily,
                                 r_inv: Rotation,
                                 ops_self: Rotation) -> tuple[npt.NDArray[np.floating],
                                                              npt.NDArray[np.integer]]:
        """
        Disorientation of orientation pairs of same crystal family from N instead of N^2 symmetry operations.

        Parameters
        ----------
        r_inv : damask.Rotation, shape (...)
            Inverse relative rotation other*~self.
        ops_self : damask.Rotation, shape (N)
            Symmetry operations of self (and other).

        Returns
        -------
        quaternion : numpy.ndarray, shape (...,4)
            Quaternion of disorientation.
        operators : numpy.ndarray of int, shape (...,2)
            Index pair of symmetrically equivalent orientations
            that result in misorientation falling into disorientation FZ.

        Notes
        -----
        The equivalent misorientations are S_j*r_inv*S_i^-1 with r_inv = other*self^-1 and S the
        symmetry operations. As the rotation angle is invariant under cyclic permutation,
        angle(S_j*r_inv*S_i^-1) = angle(r_inv*S_i^-1*S_j) and, since S_i^-1*S_j is again a
        symmetry operation of the group, the smallest angle is found among the N
        misorientations S_k*r_inv. All equivalents with this smallest angle are conjugates
        S_i*(S_k*r_inv)*S_i^-1 and one of them (or its inverse) falls into the disorientation
        fundamental zone.

        Pairs with several operators that result in the same smallest angle (e.g. misorientations
        on the boundary of the fundamental zone) are not resolved here, because the reported
        rotation and operator indices then depend on the selection among tied candidates.
        They are passed to the search over all N^2 equivalents (see :meth:`_disorientation_exhaustive`),
        which fixes the result by a deterministic rule: first candidate in index order that falls
        into the disorientation fundamental zone, with the misorientation itself taking precedence
        over its inverse.
        """
        if (shape_original := r_inv.shape) == (): r_inv = r_inv.reshape((1,))
        shape = r_inv.shape
        N = len(ops_self)

        # S_i * S_k = S_table[i,k]
        prod  = ops_self.broadcast_to((N,N),mode='right')*ops_self.broadcast_to((N,N),mode='left')
        table = np.abs(np.einsum('ikd,md->ikm',prod.quaternion,ops_self.quaternion)).argmax(axis=-1)

        # q_0 = |S_0*r_0 - S_vec . r_vec|
        w = ops_self.quaternion[...,0].reshape((N,)+(1,)*len(shape))*r_inv.quaternion[...,0] \
          - np.einsum('ki,...i->k...',ops_self.quaternion[...,1:],r_inv.quaternion[...,1:])
        np.abs(w,out=w)
        k = np.argmax(w,axis=0)

        # S_i*(S_k*r_inv)*S_i^-1
        candidates = Orientation(ops_self*(ops_self[k]*r_inv).reshape((1,)+shape)
                                 * (~ops_self).reshape((N,)+(1,)*len(shape)),
                                 family=family_self)
        forward = candidates.in_disorientation_FZ()
        ok = forward | (~candidates).in_disorientation_FZ()

        i = np.argmax(ok,axis=0)
        quat = np.take_along_axis(candidates.quaternion,i[np.newaxis,...,np.newaxis],
                                  axis=0)[0]
        np.negative(quat[...,1:],out=quat[...,1:],
                    where=(~ np.take_along_axis(forward,i[np.newaxis],axis=0)[0])[...,np.newaxis])
        operators = np.stack([i,table[i,k]],axis=-1)

        # unique smallest angle (up to numerical noise), otherwise ambiguous
        unique = np.sum(w >= np.take_along_axis(w,k[np.newaxis],axis=0)-1.e-6,axis=0) == 1
        found = np.any(ok,axis=0)

        if np.any(redo := ~(found & unique)):
            quat[redo],operators[redo] = Orientation._disorientation_exhaustive(
                family_self,~r_inv[redo],ops_self)

        return quat.reshape(shape_original+(4,)),operators.reshape(shape_original+(2,))


    @staticmethod
    def _disorientation_exhaustive(family_self: CrystalFamily,
                                   r: Rotation,
                                   ops_self: Rotation,
                                   ops_other: Rotation | None = None,
                                   family_other: CrystalFamily | None = None
                                   ) -> tuple[npt.NDArray[np.floating],
                                              npt.NDArray[np.integer]]:
        """
        Disorientation of orientation pairs from all N_self x N_other equivalents.

        Used for differing crystal families and for resolving ambiguous pairs of the same family.

        Parameters
        ----------
        r : damask.Rotation, shape (...,)
            Relative rotation self*~other.
        ops_self : damask.Rotation, shape (N_self)
            Symmetry operations of self.
        ops_other : damask.Rotation, shape (N_other), optional
            Symmetry operations of other.
            If not given, self and other are assumed to share the symmetry group.
            Candidates are then accepted if the misorientation or its inverse
            falls into the disorientation FZ, with the former taking precedence,
            and the lowest index pair is chosen (this reproduces the exhaustive
            search over all N^2 equivalents).
        family_other : str, optional
            Crystal family of other. Required if ops_other is given.

        Returns
        -------
        quaternion : numpy.ndarray, shape (...,4)
            Quaternion of disorientation in the crystal frame of self.
        operators : numpy.ndarray of int, shape (...,2)
            Index pair of symmetry operations of self and other that result in the smallest angle.
        """
        if (ops_other is None) != (family_other is None):
            raise ValueError('ops_other and family_other must be given together')

        if (shape_original := r.shape) == (): r = r.reshape((1,))
        shape = r.shape
        if ops_other is None:
            same_family = True
            ops_other = ops_self
            family_other = family_self
            tol = 1.e-6
        else:
            same_family = False
            tol = 1.e-10

        N_self = len(ops_self)
        N_other = len(ops_other)

        # S_i*r
        A = ops_self*r.reshape((1,)+shape)
        # scalar part of A_i*(S_j)^-1 (largest absolute value corresponds to smallest angle)
        # accumulated over j to avoid an N_self x N_other temporary
        w = np.empty((N_self,N_other)+shape)
        for j in range(N_other):
            w[:,j] = np.abs(np.einsum('i...d,d->i...',A.quaternion,ops_other.quaternion[j]))
        w   = w.reshape((N_self*N_other,)+shape)
        k   = np.argmax(w,axis=0)
        i,j = np.divmod(k,N_other)

        tie = np.ones(shape,dtype=bool) if same_family else \
              np.sum(w >= np.take_along_axis(w,k[np.newaxis],axis=0)-tol,axis=0) > 1

        quat = np.empty(shape+(4,))
        if np.any(tie):
            # Several equivalents with smallest angle (up to numerical noise), e.g. due to common symmetry operations
            # select the equivalent in the disorientation FZ for the pair of families, then lowest index.
            N_t = np.count_nonzero(tie)
            # (N_self*N_other,N_t)
            close  = (w >= np.max(w,axis=0)-tol)[...,tie]
            M      = np.max(np.sum(close,axis=0))
            # candidates in ascending index
            order  = np.argsort(~close,axis=0,kind='stable')[:M]
            valid  = np.take_along_axis(close,order,axis=0)                                         # (M,N_t)
            i_c,j_c = np.divmod(order,N_other)
            C  = Orientation(ops_self[i_c]*r[tie].broadcast_to((M,N_t),mode='left')
                             *~ops_other[j_c],
                             family=family_self)  # (M,N_t,4)
            forward = C.in_disorientation_FZ(family_other)
            if same_family:
                # the exhaustive search considers r = C^-1 (preferred) and C
                C_inv   = ~C
                reverse = C_inv.in_disorientation_FZ()
                ok      = valid & (forward | reverse)
                C.quaternion[reverse] = C_inv.quaternion[reverse]                                   # todo: operate on Rotation
            else:
                ok = valid & forward
            m = np.argmax(np.where(np.any(ok,axis=0,keepdims=True),ok,valid),axis=0)
            ar = np.arange(N_t)
            i[tie],j[tie] = i_c[m,ar],j_c[m,ar]
            quat[tie]     = C.quaternion[m,ar]
        if np.any(non_tie := ~tie):
            quat[non_tie] = (ops_self[i[non_tie]]*r[non_tie]*~ops_other[j[non_tie]]).quaternion

        return quat.reshape(shape_original+(4,)),np.stack([i,j],axis=-1).reshape(shape_original+(2,))


    def disorientation_angle(self: MyType,
                             other: MyType) -> npt.NDArray[np.floating]:
        """
        Calculate disorientation angle between self and given other orientation.

        Parameters
        ----------
        other : Orientation
            Orientation to which the disorientation angle is computed.
            Compatible innermost dimensions will blend.

        Returns
        -------
        omega : npt.NDArray[np.floating]
            Disorientation angle.

        References
        ----------
        Lionel Germain, personal communication.
        """
        if self.family != other.family:
            return self.disorientation(other).as_axis_angle(pair=True)[1]

        q_abs = np.abs((self*~other).quaternion)

        match self.family:
            case 'cubic':
                m1,m2,m3,m4 = np.split(q_abs,4,axis=-1)

                trace_max = np.sum(q_abs,axis=-1,keepdims=True)*.5

                mask = m1 < m2
                m1[mask],m2[mask] = m2[mask],m1[mask]
                mask = m3 < m4
                m3[mask],m4[mask] = m4[mask],m3[mask]

                mask1 = m1 > m3
                mask2 = np.logical_and(mask1,m2<m3)
                mask3 = np.logical_not(mask1)

                m2[mask2] = m3[mask2]
                m2[mask3] = np.where(m4[mask3]<m1[mask3],m1[mask3],m4[mask3])
                m1[mask3] = m3[mask3]

                trace_max = np.maximum.reduce([trace_max,m1,(m1+m2)/np.sqrt(2.)])

            case 'hexagonal':
                m1,m2,m3,m4 = np.split(q_abs,4,axis=-1)

                mask = m1 < m4
                m1[mask],m4[mask] = m4[mask],m1[mask]
                mask = m2 < m3
                m2[mask],m3[mask] = m3[mask],m2[mask]

                trace_max = np.maximum.reduce([m1,m2,
                                               m1*np.sqrt(3.)/2.+m4*.5,
                                               m2*np.sqrt(3.)/2.+m3*.5])

            case 'tetragonal':
                m1,m2,m3,m4 = np.split(q_abs,4,axis=-1)

                trace_max = np.maximum.reduce([m1,m2,m3,m4,
                                               (m1+m4)/np.sqrt(2.),
                                               (m2+m3)/np.sqrt(2.)])

            case 'orthorhombic':
                trace_max = np.maximum.reduce([q_abs[...,0:1],
                                               q_abs[...,1:2],
                                               q_abs[...,2:3],
                                               q_abs[...,3:4]])

            case 'monoclinic':
                trace_max = np.maximum(q_abs[...,0:1],
                                       q_abs[...,2:3])

            case 'triclinic':
                trace_max = q_abs[...,0:1]

        return 2.*np.arccos(np.clip(trace_max[...,0].round(15),None,1.))


    def average(self: MyType,                                                                       # type: ignore[override]
                weights: FloatSequence | None = None,
                return_cloud: bool | None = False) -> MyType |  AverageTuple:
        """
        Return orientation average over last dimension.

        Parameters
        ----------
        weights : numpy.ndarray, shape (self.shape), optional
            Relative weights of orientations.
            Defaults to equal weights.
        return_cloud : bool, optional
            Return the specific (symmetrically equivalent) orientations that were averaged.
            Defaults to False.

        Returns
        -------
        average : Orientation
            Weighted average of original Orientation field.
        cloud : Orientations, conditional
            Symmetrically equivalent version of each orientation that were actually used in averaging.

        References
        ----------
        J.C. Glez and J. Driver, Journal of Applied Crystallography 34:280-288, 2001
        https://doi.org/10.1107/S0021889801003077
        """
        eq = self.equivalent
        m  = eq.misorientation_angle(self[...,0].reshape((1,)+self.shape[:-1]+(1,))
                                                .broadcast_to(eq.shape))
        r = Rotation(np.squeeze(np.take_along_axis(eq.quaternion,
                                                   np.argmin(m,axis=0)[np.newaxis,...,np.newaxis],
                                                   axis=0),
                                axis=0))

        if return_cloud:
            return AverageTuple(self.copy(Rotation(r).average(weights)),self.copy(Rotation(r)))
        else:
            return self.copy(Rotation(r).average(weights))

    @overload
    def to_SST(self, vector: FloatSequence, proper: bool = False,
               return_operator: Literal[False] = False,
               return_operators: bool = False) -> npt.NDArray[np.floating]:
        ...
    @overload
    def to_SST(self, vector: FloatSequence, proper: bool = False,
               return_operator: Literal[True] = True,
               return_operators: bool = False) -> ToSSTTuple:
        ...
    def to_SST(self,
               vector: FloatSequence,
               proper: bool = False,
               return_operator: bool = False,
               return_operators: bool = False) -> npt.NDArray[np.floating] | ToSSTTuple:
        """
        Rotate lab frame vector to ensure it falls into (improper or proper) standard stereographic triangle of crystal symmetry.

        Parameters
        ----------
        vector : numpy.ndarray, shape (...,3)
            Lab frame vector to align with an SST crystal frame direction.
            Shape of vector blends with shape of own rotation array.
            For example, a rotation array of shape (3,2) and a vector array of shape (2,4) result in (3,2,4) outputs.
        proper : bool, optional
            Consider only vectors with z >= 0, hence combine two neighboring SSTs.
            Defaults to False.
        return_operator : bool, optional
            Return the index of the symmetrically equivalent orientation that rotated vector to SST.
            Defaults to False.

        Returns
        -------
        vector_SST : numpy.ndarray, shape (...,3)
            Rotated vector falling into SST.
        operator : numpy.ndarray of int, shape (...), conditional
            Index of the symmetrically equivalent orientation that rotated vector to SST.
        """
        if return_operators:
            warnings.warn('"return_operators" is deprecated, use "return_operator"',
                          DeprecationWarning,stacklevel=2)
        vector_ = np.array(vector,float)
        if vector_.shape[-1] != 3:
            raise ValueError('input is not a field of three-dimensional vectors')

        blend = util.shapeblender(self.shape,vector_.shape[:-1])
        eq    = self.broadcast_to(util.shapeshifter(self.shape,blend,mode='right')).equivalent
        poles = np.atleast_2d(eq @ np.broadcast_to(vector_,(1,)+blend+(3,)))
        ok    = self.in_SST(poles,proper=proper)
        ok   &= np.cumsum(ok,axis=0) == 1
        loc   = np.where(ok)
        sort  = 0 if len(loc) == 1 else np.lexsort(loc[:0:-1])

        if return_operator or return_operators:
            return ToSSTTuple(poles[ok][sort].reshape(blend+(3,)), (np.vstack(loc[:1]).T)[sort].reshape(blend))
        else:
            return poles[ok][sort].reshape(blend+(3,))


    def in_SST(self,
               vector: FloatSequence,
               proper: bool = False) -> np.bool_ | npt.NDArray[np.bool_]:
        """
        Check whether given crystal frame vector falls into standard stereographic triangle of own symmetry.

        Parameters
        ----------
        vector : numpy.ndarray, shape (...,3)
            Vector to check.
        proper : bool, optional
            Consider only vectors with z >= 0, hence combine two neighboring SSTs.
            Defaults to False.

        Returns
        -------
        in : numpy.ndarray, shape (...)
            Whether vector falls into SST.
        """
        vector_ = np.array(vector,float)
        if vector_.shape[-1] != 3:
            raise ValueError('input is not a field of three-dimensional vectors')

        if self.standard_triangle is None:                                                          # direct exit for no symmetry
            return np.ones_like(vector_[...,0],bool)

        if proper:
            components_proper   = np.around(np.einsum('...ji,...i',
                                                      np.broadcast_to(self.standard_triangle['proper'],   vector_.shape+(3,)),
                                                      vector_), 12)
            components_improper = np.around(np.einsum('...ji,...i',
                                                      np.broadcast_to(self.standard_triangle['improper'], vector_.shape+(3,)),
                                                      vector_), 12)
            return   np.all(components_proper   >= 0.0,axis=-1) \
                   | np.all(components_improper >= 0.0,axis=-1)
        else:
            components = np.around(np.einsum('...ji,...i',
                                             np.broadcast_to(self.standard_triangle['improper'], vector_.shape+(3,)),
                                             np.block([vector_[...,:2],np.abs(vector_[...,2:3])])), 12)

            return np.all(components >= 0.0,axis=-1)


    def IPF_color(self,
                  vector: FloatSequence,
                  in_SST: bool = True,
                  proper: bool = False) -> npt.NDArray[np.floating]:
        """
        Map lab frame vector to RGB color within standard stereographic triangle of own symmetry.

        Parameters
        ----------
        vector : numpy.ndarray, shape (...,3)
            Lab frame vector to colorize.
            Shape of vector blends with shape of own rotation array.
            For example, a rotation array of shape (3,2) and a vector array of shape (2,4) result in (3,2,4) outputs.
        in_SST : bool, optional
            Consider symmetrically equivalent orientations such that poles are located in SST.
            Defaults to True.
        proper : bool, optional
            Consider only vectors with z >= 0, hence combine two neighboring SSTs (with mirrored colors).
            Defaults to False.

        Returns
        -------
        rgb : numpy.ndarray, shape (...,3)
           RGB array of IPF colors.

        Examples
        --------
        Inverse pole figure color of the e_3 lab direction for a
        crystal in "Cube" orientation with cubic symmetry:

        >>> import damask
        >>> o = damask.Orientation(family='cubic')
        >>> o.IPF_color(vector=[0,0,1])
        array([1., 0., 0.])

        Sample standard triangle for hexagonal symmetry:

        >>> import damask
        >>> from matplotlib import pyplot as plt
        >>> lab = [0,0,1]
        >>> o = damask.Orientation.from_random(shape=500000,family='hexagonal')
        >>> coord = damask.util.project_equal_area(vector=o.to_SST(vector=lab))
        >>> color = o.IPF_color(vector=lab)
        >>> plt.scatter(coord[:,0],coord[:,1],color=color,s=.06)
        <matplotlib.collections.PathCollection object at ...>
        >>> plt.axis('scaled')
        (...)
        >>> plt.show(block=False)
        """
        if np.array(vector).shape[-1] != 3:
            raise ValueError('input is not a field of three-dimensional vectors')

        vector_:npt.NDArray[np.floating] = self.to_SST(vector,proper) if in_SST else \
                             self @ np.broadcast_to(vector,self.shape+(3,))

        if self.standard_triangle is None:                                                          # direct exit for no symmetry
            return np.zeros_like(vector_)

        if proper:
            components_proper   = np.around(np.einsum('...ji,...i',
                                                      np.broadcast_to(self.standard_triangle['proper'],   vector_.shape+(3,)),
                                                      vector_), 12)
            components_improper = np.around(np.einsum('...ji,...i',
                                                      np.broadcast_to(self.standard_triangle['improper'], vector_.shape+(3,)),
                                                      vector_), 12)
            in_SST_ = np.logical_or(np.all(components_proper   >= 0.0,axis=-1),
                                    np.all(components_improper >= 0.0,axis=-1))
            components = np.where((np.logical_and(in_SST_,np.all(components_proper >= 0.0,axis=-1)))[...,np.newaxis],
                                  components_proper,components_improper)
        else:
            components = np.around(np.einsum('...ji,...i',
                                             np.broadcast_to(self.standard_triangle['improper'], vector_.shape+(3,)),
                                             np.block([vector_[...,:2],np.abs(vector_[...,2:3])])), 12)

            in_SST_ = np.all(components >= 0.0,axis=-1)

        with np.errstate(invalid='ignore',divide='ignore'):
            rgb = (components/np.linalg.norm(components,axis=-1,keepdims=True))**(1./3.)            # smoothen color ramps
            rgb = np.clip(rgb,0.,1.)                                                                # clip intensity
            rgb /= np.max(rgb,axis=-1,keepdims=True)                                                # normalize to (HS)V = 1
        rgb[np.broadcast_to(~in_SST_[...,np.newaxis],rgb.shape)] = 0.0

        return rgb


####################################################################################################
    # functions that require lattice, not just family

    def to_lattice(self, *,
                   direction: FloatSequence | None = None,
                   plane: FloatSequence | None = None) -> npt.NDArray[np.floating]:                 # numpydoc ignore=PR01,PR02
        """
        Calculate lattice vector corresponding to lab frame direction or plane normal.

        Parameters
        ----------
        direction|plane : numpy.ndarray, shape (...,3)
            Real space vector along direction or
            reciprocal space vector along plane normal.
            Shape of vector blends with shape of own rotation array.
            For example, a rotation array of shape (3,2) and a vector
            array of shape (2,4) result in (3,2,4) outputs.

        Returns
        -------
        Miller : numpy.ndarray, shape (...,3)
            Lattice vector of direction or plane.
            Use util.scale_to_coprime to convert to (integer) Miller indices.

        Examples
        --------
        >>> import numpy as np
        >>> import damask
        >>> cubic = damask.Orientation.from_axis_angle(n_omega=[1,0,0,90],degrees=True,lattice='cI')
        >>> np.round(cubic.to_lattice(direction=[1, 0, 0]),3)
        array([1., 0., 0.])
        >>> np.round(cubic.to_lattice(direction=[0, 1, 0]),3)
        array([ 0., 0., -1.])
        >>> np.round(cubic.to_lattice(direction=[0, 0, 1]),3)
        array([-0., 1., 0.])
        >>> tetragonal = damask.Orientation(lattice='tI',c=0.5)
        >>> damask.util.scale_to_coprime(tetragonal.to_lattice(direction=[1,1,1]))
        array([1, 1, 2])
        >>> damask.util.scale_to_coprime(tetragonal.to_lattice(plane=[1,1,1]))
        array([2, 2, 1])
        """
        if (direction is None) == (plane is None):
            raise TypeError('specify either "direction" or "plane"')
        return (super().to_lattice(direction=self@np.asarray(direction)) if plane is None else
                super().to_lattice(plane=self@np.asarray(plane)))


    def to_frame(self, *,
                 uvw: IntSequence | None = None,
                 hkl: IntSequence | None = None,
                 uvtw: IntSequence | None = None,
                 hkil: IntSequence | None = None,
                 with_symmetry: bool = False,
                 normalize: bool = True,
                 ) -> npt.NDArray[np.floating]:                                                     # numpydoc ignore=PR01,PR02
        """
        Calculate lab frame vector along lattice direction [uvw]/[uvtw] or plane normal (hkl)/(hkil).

        Parameters
        ----------
        uvw|hkl|uvtw|hkil : numpy.ndarray, shape (...,3) or shape (...,4)
            Miller(–Bravais) indices of crystallographic direction or plane normal.
            Shape of vector blends with shape of own rotation array.
            For example, a rotation array of shape (3,2) and a vector
            array of shape (2,4) result in (3,2,4) outputs.
        with_symmetry : bool, optional
            Calculate all N symmetrically equivalent vectors.
            Defaults to False.
        normalize : bool, optional
            Normalize output vector.
            Defaults to True.

        Returns
        -------
        vector : numpy.ndarray, shape (...,3) or (N,...,3)
            Lab frame vector (or N vectors if with_symmetry) along
            [uvw]/[uvtw] direction or (hkl)/(hkil) plane normal.
        """
        v = super().to_frame(uvw=uvw,hkl=hkl,uvtw=uvtw,hkil=hkil)
        s_v = v.shape[:-1]
        blend = util.shapeblender(self.shape,s_v)
        if normalize:
            v /= np.linalg.norm(v,axis=-1,keepdims=len(s_v)>0)
        if with_symmetry:
            sym_ops = self.symmetry_operations
            s_v   += sym_ops.shape
            blend += sym_ops.shape
            v = sym_ops.broadcast_to(s_v) @ v[...,np.newaxis,:]

        return np.moveaxis(~(self.broadcast_to(blend)) @ np.broadcast_to(v,blend+(3,)),
                           -2 if with_symmetry else 0,
                           0)


    def Schmid(self, *,
               N_slip: IntSequence | Literal['*'] | None = None,
               N_twin: IntSequence | Literal['*'] | None = None) -> npt.NDArray[np.floating]:       # numpydoc ignore=PR01,PR02
        u"""
        Calculate Schmid matrix P = d ⨂ n in the lab frame for selected deformation systems.

        Parameters
        ----------
        N_slip|N_twin : '*' or sequence of int
            Number of deformation systems per family of the deformation system.
            Use '*' to select all.

        Returns
        -------
        P : numpy.ndarray, shape (N,self.shape,3,3)
            Schmid matrix for each of the N deformation systems.

        Examples
        --------
        Schmid matrix (in lab frame) of first octahedral slip system of a face-centered
        cubic crystal in "Goss" orientation.

        >>> import numpy as np
        >>> import damask
        >>> O = damask.Orientation.from_Euler_angles(phi=[0,45,0],degrees=True,lattice='cF')
        >>> np.round(O.Schmid(N_slip=[12])[0],3)
        array([[ 0.   ,  0.   ,  0.   ],
               [ 0.577,  0.   ,  0.816],
               [-0.   , -0.   , -0.   ]])

        Schmid matrix (in lab frame) of first {110}, {112}, and {123} slip systems of
        a body-centered cubic crystal in "rotated cube" orientation.

        >>> import numpy as np
        >>> import damask
        >>> O = damask.Orientation.from_directions([0,0,1],[1,0,0],lattice='cI')
        >>> np.round(O.Schmid(N_slip=[1,1,1]),3)
        array([[[ 0.408, -0.408, -0.   ],
                [ 0.408, -0.408, -0.   ],
                [ 0.408, -0.408, -0.   ]],
        <BLANKLINE>
               [[-0.236, -0.236,  0.471],
                [-0.236, -0.236,  0.471],
                [-0.236, -0.236,  0.471]],
        <BLANKLINE>
               [[ 0.463, -0.309, -0.154],
                [ 0.463, -0.309, -0.154],
                [ 0.463, -0.309, -0.154]]])

        Schmid matrix (in lab frame) of all three prismatic slip systems of a
        hexagonal crystal in "cube" orientation.

        >>> import numpy as np
        >>> import damask
        >>> O = damask.Orientation(lattice='hP')
        >>> np.round(O.Schmid(N_slip=[0,3]),3)
        array([[[ 0.   ,  1.   , -0.   ],
                [ 0.   ,  0.   ,  0.   ],
                [ 0.   ,  0.   ,  0.   ]],
        <BLANKLINE>
               [[ 0.433,  0.25 , -0.   ],
                [-0.75 , -0.433,  0.   ],
                [ 0.   ,  0.   ,  0.   ]],
        <BLANKLINE>
               [[-0.433,  0.25 , -0.   ],
                [-0.75 ,  0.433, -0.   ],
                [ 0.   ,  0.   ,  0.   ]]])
        """
        return np.moveaxis(~self @
                           super().Schmid(N_slip=N_slip,
                                          N_twin=N_twin)[(np.newaxis,)*self.ndim],
                           -3,
                           0)


    def related(self: MyType,
                model: str,
                target = None) -> MyType:
        """
        All orientations related to self by given relationship model.

        Parameters
        ----------
        model : str
            Orientation relationship model selected from self.orientation_relationships.
        target : Crystal, optional
            Crystal to transform to.
            Providing this parameter allows specification of non-standard lattice parameters.
            Default is inferred from selected model and uses standard lattice parameters.

        Returns
        -------
        rel : Orientation, shape (:,self.shape)
            Orientations related to self according to the selected
            model for the orientation relationship.

        Examples
        --------
        Face-centered cubic orientations following from a
        body-centered cubic crystal in "Cube" orientation according
        to the Bain orientation relationship (cF -> cI).

        >>> import numpy as np
        >>> import damask
        >>> damask.Orientation(lattice='cF').related('Bain')
        Crystal family: cubic
        Bravais lattice: cI
        a=1 m, b=1 m, c=1 m
        α=90°, β=90°, γ=90°
        array([( 6.53281482e-01,     2.70598050e-01,  6.53281482e-01,  2.70598050e-01),
               ( 2.70598050e-01,    -2.70598050e-01, -6.53281482e-01, -6.53281482e-01),
               ( 9.23879533e-01,    -5.55111512e-17, -2.77555756e-17, -3.82683432e-01)])
        """
        lattice,o = self.relation_operations(model,target)
        target = Crystal(lattice=lattice) if target is None else target
        return Orientation(rotation=o*Rotation(self.quaternion)[np.newaxis,...],                    # type: ignore[return-value]
                           lattice=target.lattice,
                           a=target.a,
                           b=target.b,
                           c=target.c,
                           alpha=target.alpha,
                           beta =target.beta,
                           gamma=target.gamma,
                           )


    def resolved_shear_stress(self, sigma: npt.NDArray[np.floating], *,
                              N_slip: IntSequence | Literal['*'] | None = None,
                              N_twin: IntSequence | Literal['*'] | None = None) -> npt.NDArray[np.floating]: # numpydoc ignore=PR01,PR02
        """
        Calculate resolved shear stress on slip or twin systems.

        Parameters
        ----------
        N_slip|N_twin : '*' or sequence of int
            Number of deformation systems per family of the deformation system.
            Use '*' to select all.
        sigma : numpy.ndarray, shape (...,3,3)
            Cauchy stress.
            Shape of vector blends with shape of own rotation array.
            For example, a rotation array of shape (3,2) and a stress array of shape (2,4) result in (3,2,4) outputs.

        Returns
        -------
        tau : numpy.ndarray, shape (N,...)
            Resolved shear stress for each of the N deformation systems.

        """
        blend = util.shapeblender(self.shape,sigma.shape[:-2])
        return np.einsum('...jk,...jk',
                         self.broadcast_to(blend).Schmid(N_slip=N_slip,N_twin=N_twin),
                         np.broadcast_to(sigma,blend+sigma.shape[-2:]))
