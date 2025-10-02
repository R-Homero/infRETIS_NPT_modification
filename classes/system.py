"""Defines the snapshot system class."""

from __future__ import annotations

import logging
from copy import copy
from typing import Dict, List, Optional, Tuple
import os

import numpy as np

logger = logging.getLogger(__name__)
logger.addHandler(logging.NullHandler())


class System:
    """Define the representation of System snapshots.

    The system is intended for sharing the current configuration (of a
    frame in a path) between different methods.
    """

    def __init__(self,temperature=None) -> None:
        """Initiate class."""
        self.config: Tuple[str, int]        = ("", -1)
        self.order: List[float]             = [-float("nan")]
        self.pos: np.ndarray                = np.zeros(0)
        self.vel: np.ndarray                = np.zeros(0)
        self.vel_rev: bool                  = False
        self.ekin: Optional[float]          = None
        self.vpot: Optional[float]          = None
        self.enthalpy: Optional[float]      = None
        self.volume: Optional[float]        = None
        self.box: Optional[np.ndarray]      = np.zeros((3, 3))
        # self.temperature: Dict[str, float]  = {}
        self.temperature                    = {'set': temperature, 'dof': None, 'beta': None}
        self.temperature['beta']            = self.calculate_beta(temperature)
        self.beta: Optional[float]          = self.calculate_beta(temperature)
        self.atom_types: List[int,int]      = self.get_atom_types(self.config)
        
    def copy(self) -> System:
        """Return a copy of this system."""
        system_copy = copy(self)
        return system_copy

    def set_pos(self, pos: Tuple[str, int]) -> None:
        """Set positions for the particles."""
        self.config = (pos[0], pos[1])

    def get_atom_types(self,config: Dict[str, Any]) -> np.ndarray:
        """Get the atom type for each particle if it is not included
        in trajectory dump file"""
        if self.config[0] == "":
            id_type = np.zeros(0, dtype=int)
        else:
            initial_system_file = os.path.join(self.config["engine"]["lammps_input"], self.config["simulation"]["initial_system"])
            posvel = np.genfromtxt(initial_system_file, skip_header=17, max_rows=n_atoms) 
            id_type = posvel[:, 2].astype(int)  
            print(initial_system_file)
            print(pd.DataFrame(posvel))
            exit()
        return id_type

    def calculate_beta(self,temperature: Optional[float] = None) -> Optional[float]:
        r"""Return the so-called beta factor for the system.

        Beta is defined as :math:`\beta = 1/(k_\text{B} \times T)`
        where :math:`k_\text{B}` is the Boltzmann constant and the
        temperature `T` is either specified in the parameters or assumed
        equal to the set temperature of the system.

        Parameters
        ----------
        temperature : float, optional
            The temperature of the system. If the temperature
            is not given, `self.temperature` will be used.

        Returns
        -------
        out : float
            The calculated beta factor, or None if no temperature data
            is available.

        """
        if temperature is None:
            return None
        else:
            return 1.0 / (temperature * 8.6173303e-5)
        # if self.temperature['set'] is None:
        #         return None
        # else:
        #     temperature = self.temperature['set']
        #     return 1.0 / (temperature * 8.6173303e-5)
        # if temperature is None:
        #     if self.temperature['set'] is None:
        #         return None
        #     else:
        #         temperature = self.temperature['set']
        # return 1.0 / (temperature * CONSTANTS['kB'][self.units])
        
