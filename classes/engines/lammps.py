"""Define the engine for using LAMMPS."""

from __future__ import annotations

import logging
import os
import shlex
import signal
import subprocess
import random
from pathlib import Path
from time import sleep
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple, Union

import numpy as np
import pandas as pd

from infretis.classes.engines.cp2k import kinetic_energy, reset_momentum
from infretis.classes.engines.enginebase import EngineBase
from infretis.classes.engines.engineparts import (
    ReadAndProcessOnTheFly,
    lammpstrj_reader,
)

if TYPE_CHECKING:  # pragma: nocover
    from infretis.classes.formatter import FileIO
    from infretis.classes.path import Path as InfPath
    from infretis.classes.system import System
import shutil

logger = logging.getLogger(__name__)  # pylint: disable=invalid-name
logger.addHandler(logging.NullHandler())
DEBUG = False
#...................................................................................
# # Let us define the LAMMPS commands PyRETIS will make use of:

# 1) The commands related to the order parameter.
# This first command is to ensure that the order parameter is
# calculated also for cases where we do not run any MD steps. This
# can for instance be when we are generating velocities:
ORDER_HACK = """run 0 every 1 "print '{}' file {} screen no" # :-)"""
#ORDER_HACK = """run 0 every 1 "print '$(step) $(v_density_cluster)'" # :-)"""
# The parameter is here the variables to print.
# The next command is outputting the order parameter:
ORDER_FIX = 'fix order_output all print {} "{}" append {} screen no'
# The parameters are: frequency, variables to print and the file name.

# 2) The commands related to thermodynamic output:
# Define a thermo style for LAMMPS:
THERMO_STYLE = 'thermo_style custom step temp press pe ke etotal pxx pyy pzz pxy pxz pyz lx ly lz vol enthalpy atoms'   # EDITED: extra thermo must be in variables

# 3) The commands related to trajectory output and intput:
TRAJ_DUMP = 'dump {} all custom {} {} id {}'
# The three parameters are here: dump-id, frequency, output file name
# and the format for what to print. What to print depends on the number
# dimensions we consider and this is defined below:
TRAJ_OUT = {
    1: 'x vx ix',
    2: 'x y vx vy ix iy',
    3: 'x y z vx vy vz ix iy iz',
}
# Modify the format for the output by increasing the number of digits
# used for positions and velocities:
TRAJ_FMT = 'dump_modify {} format {} %23.16g'
# The parameter is here the dump-id and the column to apply it to.
# Add a command to undump the trajectory
TRAJ_UNDUMP = 'undump traj_pyretis'
# We also need to read in trajectories and/or snapshots:
READ_DUMP = 'read_dump {}/{} {} {} box yes'
# The parameters are: the filename and the index in that file.
# The next command will read in LAMMPS restart files:
READ_RESTART = 'read_restart {}'
# The parameter is here the file name.

# 4) The commands for generating velocities:
GENERATE_VEL = 'velocity all create ${SET_TEMP} ${VEL_SEED} dist gaussian'
# The parameters are here the temperature and the random seed, which
# are actually set elsewhere in the LAMMPS input script.
# The next command sets the seed to use:
GENERATE_VEL_SEED = 'variable VEL_SEED equal {}'
# The parameter is here the seed to use.

# 5) The commands for stopping a simulation based on the order parameter
# and the given interface positions:
INTERFACE_RIGHT_FIX = 'fix op_stop_right all halt {} v_op_1 > {}'
# The parameters are here the frequency and the right interface.
INTERFACE_LEFT_FIX = 'fix op_stop_left all halt {} v_op_1 < {}'
# The parameters are here the frequency and the left interface.

# 6) The commands for rescaling energies if this is requested:
RESCALE_ENERGY = [
    'variable ke_rescale equal "v_SET_ENERGY - pe"',
    'variable alpha equal "sqrt(v_ke_rescale / ke)"',
]
# Here we need different commands, depending on the number
# of dimensions we are simulating. These are hard-coded below:
RESCALE_DIM = {
    3: [
        'variable vx atom "v_alpha * vx"',
        'variable vy atom "v_alpha * vy"',
        'variable vz atom "v_alpha * vz"',
        'velocity all set v_vx v_vy v_vz',
        ],
    2: [
        'variable vx atom "v_alpha * vx"',
        'variable vy atom "v_alpha * vy"',
        'velocity all set v_vx v_vy 0.0',
        ],
    1: [
        'variable vx atom "v_alpha * vx"',
        'velocity all set v_vx 0.0 0.0',
        ],
}

# 7) Commands for reversing velocities:
# First the command for reversing:
VEL_REV = 'variable        v{0} atom -v{0}'
# The argument is here to dimension to apply this to, e.g. "x".
# Then, the command to actually set the velocities.
VEL_SET = 'velocity        all set {} {} {}'
# The arguments are the velocities to set, either v_vx, v_vy, v_vz
# or "NULL". 
#................................................................................... 

def wc_lines(path):
	wc_string 	= f"wc -l {path}"
	out 		= subprocess.run(['wc','-l',path], capture_output=True, text=True, check=True).stdout
	return int(out.split()[0])

def sed_line(path,line_number):
	if isinstance(line_number, int):
		line_number = str(line_number)
	out 			= subprocess.run(['sed', '-n', f'{line_number}p;{line_number}q', '--', path], capture_output=True, check=True,text=True).stdout
	return int(out.split()[0])

def awk_timesteps(path):
	awk_string 	= "awk '/^ITEM: TIMESTEP$/{getline; print}'" + f' {path}'
	out 		= subprocess.run(awk_string, shell=True, capture_output=True, text=True, check=True).stdout
	return [int(i) for i in out.split()]

def find_index(infile, steps_lines, given_frame,n_blocks):
	fist_quarter_step 	= sed_line(infile,steps_lines[n_blocks//4])
	second_quarter_step 	= sed_line(infile,steps_lines[n_blocks//2])
	third_quarter_step 	= sed_line(infile,steps_lines[3*n_blocks//4])
	last_element   		= sed_line(infile,steps_lines[-1])
	if given_frame < fist_quarter_step:
		print(f"Passed frame is in first quarter") if DEBUG else None
		time_steps_ns 	= [sed_line(infile,s_i) for s_i in steps_lines[:n_blocks//4]]
		index 			= time_steps_ns.index(given_frame)
	elif given_frame == fist_quarter_step:
		print(f"Passed frame is exactly at first quarter") if DEBUG else None
		index 			= n_blocks//4
	elif fist_quarter_step < given_frame < second_quarter_step:
		print(f"Passed frame is in second quarter") if DEBUG else None
		time_steps_ns 	= [sed_line(infile,s_i) for s_i in steps_lines[n_blocks//4:n_blocks//2]]
		index 			= time_steps_ns.index(given_frame) + n_blocks//4
	elif given_frame == second_quarter_step:
		print(f"Passed frame is exactly at second quarter") if DEBUG else None
		index 			= n_blocks//2
	elif second_quarter_step < given_frame < third_quarter_step:
		print(f"Passed frame is in third quarter") if DEBUG else None
		time_steps_ns 	= [sed_line(infile,s_i) for s_i in steps_lines[n_blocks//2:3*n_blocks//4]]
		index 			= time_steps_ns.index(given_frame) + n_blocks//2
	elif given_frame == third_quarter_step:
		print(f"Passed frame is exactly at third quarter") if DEBUG else None
		index 			= 3*n_blocks//4
	elif third_quarter_step < given_frame < last_element:
		print(f"Passed frame is in fourth quarter") if DEBUG else None
		time_steps_ns 	= [sed_line(infile,s_i) for s_i in steps_lines[3*n_blocks//4:]]
		index 			= time_steps_ns.index(given_frame) + 3*n_blocks//4
	elif given_frame == last_element:
		print(f"Passed frame is exactly at last element") if DEBUG else None
		index 			= n_blocks - 1
	return index

def write_lammpstrj(
    outfile: str,
    id_type: np.ndarray,
    pos: np.ndarray,
    vel: np.ndarray,
    box: Optional[np.ndarray],
    append: bool = False,
) -> None:
    """Write a LAMMPS trajectory frame in .lammpstrj format.

    This method assumes a dump format from LAMMPS of:
    `dump id type x y z vx vy vz id`.

    Args:
        outfile: Path to the file to write.
        id_type:
        pos: The positions to write.
        vel: The velocities to write.
        box: The simulation box to write (if available).
        append: If True, the `outfile` will be appended to,
            otherwise, `outfile` will be overwritten.
    """
    filemode = "a" if append else "w"
    with open(outfile, filemode) as writefile:
        to_write = (
            f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{pos.shape[0]}\nITEM: BOX BOUNDS xy xz yz pp pp pp\n"
        )

        if box is not None:
            for box_vector in box:
                to_write += " ".join(box_vector.astype(str)) + "\n"
        to_write += "ITEM: ATOMS id type x y z vx vy vz\n"
        for t, x, v in zip(id_type, pos, vel):
            to_write += (
                " ".join(t.astype(int).astype(str))
                + " "
                + " ".join(x.astype(str))
                + " "
                + " ".join(v.astype(str))
                + "\n"
            )
        writefile.write(to_write)


def read_lammpstrj(
    infile: str, frame: int, n_atoms: int, type_file: Optional[str] = None
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Read a single frame from a LAMMPS trajectory.

    Args:
        infile: The path to the file to read.
        frame: The index of the frame to read from `infile`.
        n_atoms: The number of atoms to read.

    Returns:
        A tuple containing:
            - The id type for the particles.
            - The positions.
            - The velocities.
            - The simulation box.

    Note:
        - The atoms are sorted according to their index, so that
            (index-based) order calculations are correct.
    """
    # logger.info(f"Reading {infile}, frame {frame}, n_atoms {n_atoms}, type_file {type_file}")
    frame_initial       = np.genfromtxt(infile, skip_header=1, max_rows=1, dtype=int)
    columns             = np.genfromtxt(infile, skip_header=8,max_rows=1,dtype=None, encoding='utf-8',)[2:].tolist()
    x_p, y_p, z_p       = columns.index('x'), columns.index('y'), columns.index('z')
    vx_p, vy_p, vz_p    = columns.index('vx'), columns.index('vy'), columns.index('vz')
    block_size          = n_atoms + 9
    
    #. Find correct frame to use genfromtxt .........................
    if frame_initial != 0:
        frame_passed    = frame
        timestesps_file = awk_timesteps(infile)
        frame 	        = int(timestesps_file.index(frame_passed))
        if DEBUG:
            frame_test  = np.genfromtxt(infile, skip_header=block_size * frame +1, max_rows=1)
            print(f'Total steps in file: 	 {len(timestesps_file)}')
            print(f"Frame in timestep list?: {frame_passed in timestesps_file}")
            print(f"Timestep index:          {frame}")
            print(f"Frame match:             {frame == frame_passed}")
    #. ........................................................  
    #task  
    box                 = np.genfromtxt(infile, skip_header=block_size * frame + 5, max_rows=3)
    posvel              = np.genfromtxt(infile, skip_header=block_size * frame + 9, max_rows=n_atoms)
    # if posvel.ndim == 1:
    #     print(f"Infile:       {infile}")
    #     print(f"Passed frame: {frame_passed}")
    #     print(f"Frame:        {frame}")
    #     print(f"Box:          {box}")
    #     print(f"posvel:       {posvel.shape}")
    #     print(posvel)
    #     raise ValueError("posvel is 1D. Check the input file format.")
    id_sorted           = np.argsort(posvel[:, 0])
    pos                 = posvel[np.ix_(id_sorted, [x_p, y_p, z_p])]
    vel                 = posvel[np.ix_(id_sorted, [vx_p, vy_p, vz_p])]
    if not columns[0] == columns[-1]:
        # pos             = posvel[id_sorted, [x_p, y_p, z_p]]
        # pos         = posvel[id_sorted, 1:4]
        # vel         = posvel[id_sorted, 4:7]
        id_type         = get_atom_types(n_atoms, type_file)
    else:
        id_type         = posvel[id_sorted, :2]

    return id_type, pos, vel, box


def read_energies(filename: str) -> Dict[str, np.ndarray]:
    """Read energies from a LAMMPS log file.

    This method is used to read the thermodynamic output from a
    simulation (e.g., potential and kinetic energies).

    Args:
        filename: The path to the LAMMPS log file to read.

    Returns:
        A dictionary containing the data we found in the file.
    """
    energy_keys = []
    energy_data: Dict[str, List[Union[float, int]]] = {}
    read_energy = False
    with open(filename, encoding="utf-8") as logfile:
        for lines in logfile:
            if "Step" in lines.split():
                # Assume that this is the start of the thermo output.
                energy_keys = [i.strip() for i in lines.strip().split()]
                for key in energy_keys:
                    # Note: This will discard the previously read
                    # thermodynamic data. This is because we only want
                    # to read the final section of thermodynamic data,
                    # which, by construction of the LAMMPS input file,
                    # correspond to the output of the MD run.
                    energy_data[key] = []
                read_energy = True
                continue
            if lines.startswith("Loop time"):
                # Assume this marks the end of the thermo output.
                read_energy = False
                energy_keys = []
                continue
            if read_energy and energy_keys:
                # Assume that we are reading energies.
                try:
                    data = [float(i) for i in lines.strip().split()]
                except ValueError:
                    # Some text has snuck into the thermo output,
                    # ignore it:
                    continue
                for key, value in zip(energy_keys, data):
                    if key == "Step":
                        energy_data[key].append(int(value))
                    else:
                        energy_data[key].append(value)
    return {key: np.array(val) for key, val in energy_data.items()}


def write_for_run(
    infile: Union[str, Path],
    outfile: Union[str, Path],
    input_settings: Optional[Dict[str, Any]] = None,
) -> None:
    """Create input file to perform n steps with LAMMPS.

    Currently, we define a set of variables starting with `infretis_`
    at the beginning of the `lammps.input` template file, which are
    simply replaced in this function. See the examples for the
    `lammps.input` file structures.

    The variables to be replaced are:
        - `infretis_timestep`: the timestep.
        - `infretis_nsteps`: number of infretis steps, equals
            `path.maxlen * self.subcycles`.
        - `infretis_subcycles`: The number of subcycles
        - `infretis_initconf`: The path to the initial configuration
            for the LAMMPS simulation.
        - `infretis_name`: name of the current project
        - `infretis_lammpsdata`: The path to the LAMMPS data file.
        - `infretis_temperature`: The temperature of the simulation.

    Args:
        infile: Path to the LAMMPS input template.
        outfile: Path to the LAMMPS file to create.
        input_settings: Dictionary with the input settings to use.
    """
    if input_settings is None:
        input_settings = {}
    not_found = {key: 0 for key in input_settings.keys()}
    with open(infile) as readfile:
        with open(outfile, "w") as writefile:
            for line in readfile:
                spl = line.split()
                for var in input_settings.keys():
                    if var in spl:
                        line = line.replace(var, str(input_settings[var]))
                        # remove found item from dict
                        not_found.pop(var)

                writefile.write(line)
    # check if we found all keys
    if len(not_found.keys()) != 0:
        raise ValueError(
            "Did not find the following keys"
            + f"{not_found.keys()} in {os.path.abspath(infile)}"
        )


def get_atom_masses(lammps_data: Union[str, Path], atom_style) -> np.ndarray:
    """Read atom masses from a LAMMPS data file.

    TODO: atom style dependent!!

    Args:
        lammps_data: Path to the LAMMPS data file to read.

        atom_style: The style used in lammps. Supports 'full' and 'charge'.

    Returns:
        An array with the masses read from the file.
    """
    col = {"full": 2, "charge": 1, "atomic":1}
    if atom_style not in col:
        raise NotImplementedError(f"Style {atom_style}' not supported yet.")
    n_atoms = 0
    n_atom_types = 0
    atom_type_masses = np.zeros(0)
    atoms = np.zeros(0)
    with open(lammps_data) as readfile:
        for i, line in enumerate(readfile):
            spl = line.split()
            # skip empty lines
            if not spl:
                continue
            # get number of atoms
            if len(spl) == 2 and "atoms" == spl[1]:
                n_atoms = int(spl[0])
            elif len(spl) == 3 and spl[1] == "atom" and spl[2] == "types":
                n_atom_types = int(spl[0])
            elif spl and spl[0] == "Masses":
                atom_type_masses = np.genfromtxt(
                    lammps_data, skip_header=i + 1, max_rows=n_atom_types
                ).reshape(-1, 2)
            elif spl[0] == "Atoms":
                atoms = np.genfromtxt(
                    lammps_data, skip_header=i + 1, max_rows=n_atoms
                )
                # sort atoms according to index
                idx = np.argsort(atoms[:, 0])
                atoms = atoms[idx]
    # if we did not find all of the information
    if n_atoms == 0 or n_atom_types == 0:
        raise ValueError(
            f"Could not read atom masses from {lammps_data}. \
                         Found {n_atoms} atoms and {n_atom_types} atom_types."
        )
    masses = np.zeros((n_atoms, 1))
    for atom_type in range(1, n_atom_types + 1):
        idx = np.where(atoms[:, col[atom_style]] == atom_type)[0]
        masses[idx] = atom_type_masses[atom_type - 1, 1]
    return masses


def shift_boxbounds(
    xyz: np.ndarray, box: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Shift positions so that the lower box bounds are 0.

    Args:
        xyz: The positions to shift.
        box: The box boundaries.

    Returns:
        A tuple containing:
            - The shifted positions.
            - A flattended version of the upper box bounds.
            - The original box
            - The shifted box

    """
    #! Maybe not for triclinic ----------- 
    xyz -= box[:, 0]
    box_original = box.copy()
    box[:, 1] -= box[:, 0]
    return xyz, box[:, 1].flatten(), box_original, box


def check_lammps_input(lmp_inp):
    """Check that the lammps input file contains the mandatory lines.

    We only check that each string of the mandatory list is contained
    within any of the lammps input lines.

    Note that it cannot correct for exotic situations such as e.g. line breaks
    in the lammps input file.
    """
    mandatory = [
        "variable subcycles index infretis_subcycles",
        "variable timestep index infretis_timestep",
        "variable nsteps index infretis_nsteps",
        "variable initconf index infretis_initconf",
        "variable name index infretis_name",
        "variable lammpsdata index infretis_lammpsdata",
        "variable temperature index infretis_temperature",
        "variable seed index infretis_seed",
        "dump 1 all custom ${subcycles} ${name}.lammpstrj"  # nocomma
        " id type x y z vx vy vz ix iy iz id",
        "read_dump ${initconf} 0 x y z vx vy vz box yes",
        "thermo ${subcycles}",
        "thermo_style custom step temp ke pe etotal pxx pyy pzz pxy pxz pyz press lx ly lz vol enthalpy atoms",
        "timestep ${timestep}",
        "run ${nsteps}",
    ]

    with open(lmp_inp) as rfile:
        for line in rfile:
            for i, lmp_cmd in enumerate(mandatory):
                curr_cmd = " ".join(line.split())
                if lmp_cmd in curr_cmd:
                    mandatory.pop(i)
        if len(mandatory) != 0:
            raise ValueError(
                f"Did not find the following commands in {lmp_inp}:\n"
                f"{mandatory}"
            )


def get_atom_types(n_atoms,type_file) -> np.ndarray:
    """Get the atom type for each particle if it is not included
    in trajectory dump file"""
    initial_system_file = Path('/home/hreyesp1/scratch16-mfalk1/homero/infRETIS/MgAl/lammps_input') / 'lammps.data'
    # posvel = np.genfromtxt(initial_system_file, skip_header=17, max_rows=n_atoms)   
    posvel = np.genfromtxt(type_file, skip_header=17, max_rows=n_atoms)   
    
    return posvel[:, :2].astype(int)

def read_lammps_input(filename):
    """Read a LAMMPS input file.

    This will read in a LAMMPS input file and can be used to read
    the value of particular settings, for instance the time step.

    Parameters
    ----------
    filename : string
        The path to the LAMMPS input file.

    Returns
    -------
    out : list of tuples
        The settings found in the LAMMPS input file. The tuples are
        on the form `(keyword, setting)`.

    """
    settings = []
    with open(filename, 'r') as infile:
        for lines in infile:
            current_line, _, _ = lines.strip().partition('#')
            split = current_line.split()
            if split:
                keyword, setting = split[0], split[1:]
                settings.append((keyword, ' '.join(setting)))
    return settings

def system_to_lammps(system, reverse_velocities, dimension,path_original,thermo_output):
    """Convert a LAMMPS system into LAMMPS commands for loading it.

    This method will convert a system created by LAMMPS into
    LAMMPS commands, so that LAMMPS can read the given snapshot
    and use it.

    Parameters
    ----------
    system : object like :py:class:`.System`
        The system we are converting.
    reverse_velocities : boolean
        True if the velocities in the system are to be reversed.
    dimension : integer
        The number of dimensions used in the LAMMPS simulation.

    Returns
    -------
    out : list of strings
        The commands needed by LAMMPS to read the configuration.

    """
    print('\t 3. System to lammps '+ '-'*10)
    # config = system.config
    config = list(system.config)
    lammps = []
    if config[0].endswith('.restart') and config[1] == 0:
        # Assume that this is a LAMMPS restart file.
        lammps.append('# PyRETIS requested a LAMMPS restart file:')
        lammps.append(READ_RESTART.format(config[0]))
        print('\t\t\t' + f'PyRETIS requested a LAMMPS restart file' + '\n')
    elif config[0].endswith('.data') and config[1] == 0:
        # Assume that this is a LAMMPS data file AND that there
        # is already a line in the LAMMPS input file reading this
        # file. The motivation behind this is that we define this
        # file type to be the initial configuration and that data files
        # will never be used for something else.
        lammps.append(
            '# PyRETIS requested the LAMMPS data file: {}'.format(config[0])
        )
        print('\t\t\t' + f'PyRETIS requested the LAMMPS data file')
        print('\t\t\t\t' + f'{config[0]}' + '\n')
    else:
        # Assume that this is a LAMMPS trajectory.
        lammps.append('# PyRETIS requested the following snapshot:')
        
        print('\t\t\t' + f'PyRETIS requested the following snapshot:')
        print('\t\t\t\t' + f'{config}' + '\n')
        # print(f" - Path: {path_original}")
        # print(f" - File: {config[0]}")
        if path_original in config[0]:
            fixed_path = config[0].replace(path_original+'/','')
            config[0] = fixed_path
        # print(f" - File rename: {config[0]}")
        if ('trajF' in config[0] or 'trajB' in config[0]) and (0 < config[1] < 1000):
            # config[1] *= 1000
            config[1] *= thermo_output
        #task Do I need ix iy iz?
        #task Can I add it to trajB and trajF files? Or should I remove it?  
        # print(f" - Frame: {config[1]}")
        # print(f" - Data:  {TRAJ_OUT[dimension]}")
        # print('.'*30)
        # task remove last "/" from path_original
        lammps.append(
            READ_DUMP.format(path_original,config[0], config[1], TRAJ_OUT[dimension])
        )
        lammps.append('# Reset time step:')
        lammps.append('reset_timestep 0')
    if reverse_velocities:
        # We add commands for reversing the velocities:
        lammps.append('# PyRETIS requested reversing of velocities:')
        vel = ['NULL', 'NULL', 'NULL']
        for i, dim in enumerate(['x', 'y', 'z'][:dimension]):
            lammps.append(VEL_REV.format(dim))
            vel[i] = 'v_v{}'.format(dim)
        lammps.append(VEL_SET.format(*vel)) # EDITED: original : VEL_SET
        lammps.append('run 0')
    return lammps

def _add_generate_vel(settings):
    """Add generation of velocities to the LAMMPS input."""
    lines = []
    if 'generate_vel' in settings:
        seed = settings['generate_vel'].get('seed', 1)
        lines.append('')
        lines.append('### PyRETIS requested random velocities #############')
        lines.append(GENERATE_VEL_SEED.format(seed))
        lines.append(GENERATE_VEL)
        lines.append('run 0')
        if settings['generate_vel'].get('rescale', None):
            for i in RESCALE_ENERGY:
                lines.append(i)
            for i in RESCALE_DIM[settings['dimension']]:
                lines.append(i)
    return lines

def _add_traj_dump(settings):
    """Add the dump commands for storing the LAMMPS trajectory."""
    lines = [
        '','### PyRETIS trajectory settings #####################',
        '# PyRETIS requested the following trajectory output:',
    ]
    lines.append(
        TRAJ_DUMP.format(
            'traj_pyretis',
            settings['subcycles'],
            settings['traj'],
            TRAJ_OUT[settings['dimension']],
        )
    )
    # Format for positions:
    idx = 0
    for i in range(int(settings['dimension'])):
        idx = i + 2
        lines.append(TRAJ_FMT.format('traj_pyretis', idx))
    # Format for velocities:
    for i in range(int(settings['dimension'])):
        lines.append(TRAJ_FMT.format('traj_pyretis', idx + 1 + i))
    return lines

def _add_order_fix(settings):
    """Add the fix for printing the order parameter for LAMMPS."""
    lines = []
    if 'order-fix' in settings:
        logger.debug('Adding fix for order parameter to LAMMPS input.')
        lines.append('')
        lines.append('### Order parameter fix #############################')
        for line in settings['order-fix']:
            lines.append(line)
    return lines

def _add_stopping_condition(settings):
    """Add the interface stopping condition to the LAMMPS input."""
    lines = []
    if 'interfaces' in settings:
        lines.append('# Stopping condition fix:')
        lines.append(
            INTERFACE_RIGHT_FIX.format(
                settings['subcycles'],
                settings['interfaces'][-1],
            )
        )
        if abs(settings['interfaces'][0]) != float('inf'):
            lines.append(
                INTERFACE_LEFT_FIX.format(
                    settings['subcycles'],
                    settings['interfaces'][0],
                )
            )
    return lines

def add_to_lammps_input(infile, outfile, to_add):
    """Add PyRETIS specific settings to an input file for LAMMPS.

    This method will append settings needed by PyRETIS to an input
    file for LAMMPS.

    Parameters
    ----------
    infile : string
        Path to a file which contains the LAMMPS settings.
    outfile : string
        Path to the file we should create.
    to_add : list of strings
        The settings to add for PyRETIS.

    """
    if os.path.isfile(outfile):
        logger.debug(
            '"%s" exists and will be overwritten by PyRETIS.', outfile
        )
    with open(infile, 'r') as indata:
        data = indata.read()
        with open(outfile, 'w') as output:
            output.write(data)
            output.write('\n'.join(to_add))


class LAMMPSEngine(EngineBase):
    """Define a engine for running MD with LAMMPS.

    TO DO:
    * Add possibility to use LAMMPS internally to modify the velocities
    such that all constraints (e.g. between bonds) are fulfilled.
    external_orderparameter : boolean

    * Velocity generation depends on units... only 'real' atm

    * Fix "exe_path" and "exe_dir", use one but not both...

    * Fix mpi in cp2k?

    * For small systems the engine is so fast that whole trajectory
    finishes before we managed to check for a crossing, leading to
    large files.

    * Make LAMMPS remove and replace commands in input
    instead of making variables. Much easier to run md with
    the same input file

    * Periodicity in LAMMPS has to take into account hi and lo box bounds:
    As of now, we subtract the lower bounds from the positions and the box
    vectors to create a regular box with 0 lower bounds. This is hard coded
    in _propagate_from() when calculating, and also in _read_configuration().

    * external_orderparameter. If this is set to true, we read
    in the orderparameter from and external file. May be useful when the
    orderparameter is calculated internally in LAMMPS for expensive
    calculations such as in nucleation, or any other fancy stuff.
    """

    def __init__(
        self,
        lmp: str,
        input_path: Union[str, Path],
        timestep: float,
        subcycles: int,
        temperature: float,
        atom_style: str = "full",
        exe_path: Path = Path(".").resolve(),
        sleep: float = 0.1,
        units: str = 'metal',
        initial_system: Optional[str] = 'lammps.data'
    ):
        """Initialize the LAMMPS simulation engine.

        Args:
            lmp: The name of/path to the LAMMPS executable.
            input_path: The path to the directory containing the
                LAMMPS input files.
            timestep: The MD time step to use for LAMMPS.
            subcycles: The number of subcycles to use for each
                InfRetis step.
            temperature: The temperature of the simulation. Check that
                this is specified correctly.
            atom_style: The lammps atom_style, supported values are 'full' and
                'real'.
            exe_path: The path to the directory where `input_path` is,
                in case `input_path` is a relative path.
            sleep: A time in seconds used for waiting between attempts to read
                the LAMMPS output.
        """
        super().__init__("LAMMPS external engine", timestep, subcycles)
        self.lmp = shlex.split(lmp)
        self.lmp_command = shlex.split(lmp)
        # print(self.lmp)
        # print('-+-'*30)
        self.name = "lammps"
        self.sleep = sleep
        self.exe_path = exe_path
        self.input_path = (Path(exe_path) / input_path).resolve()
        self.ext = "lammpstrj"
        #task set atom type as attribute so it's only calculated once 

        self.input_files = {
            "data": self.input_path / initial_system,
            "input": self.input_path / "lammps.input",
            "order": self.input_path / "order.in",
            "input_retis": self.input_path / "lammps_retis.input"
        }
        # !-----
        #  input_files = {
        #     'conf': 'system.data',
        #     'template': 'lammps.in',  # The template file for LAMMPS.
        #     'order': 'order.in',  # Definition of the order parameter.
        # }
        # !-----
        check_lammps_input(self.input_files["input"])
        self.atom_style = atom_style
        self.mass = get_atom_masses(self.input_files["data"], self.atom_style)
        self.n_atoms = self.mass.shape[0]
        self.temperature = temperature
        self.units = 'metal'
        if self.units == 'real':
            self.kb = 1.987204259e-3  # kcal/(mol*K)
        elif self.units == 'metal':
            self.kb = 8.617333262e-5  # eV/K
        self._beta = 1 / (self.kb * self.temperature)
        self.order_function: Optional[OrderParameter] = None

    def _propagate_from(
        self,
        name: str,
        path: InfPath,
        system: System,
        ens_set: Dict[str, Any],
        msg_file: FileIO,
        reverse: bool = False,) -> Tuple[bool, str]:
        
        print('\t 8. Propagate from ' + '-'*10)

        status = f"propagating with LAMMPS (reverse = {reverse})"
        interfaces = ens_set["interfaces"]
        logger.debug(status)
        success = False
        left, _, right = interfaces
        initial_conf = system.config[0]

        xyzi, veli, boxi, _, box_original_i, box_new_i = self._read_configuration(initial_conf)
        # shift box such that lower bounds are zero
        order = self.calculate_order(system, xyz=xyzi, vel=veli, box=box_original_i)
        
        # print('='*30)
        # print(f"# atoms:     {xyzi.shape[0]}\n")
        # print(f"Positions:\n {xyzi}")
        # print(f"\nVelocities:\n {veli}")
        # print(f"\nBox:\n {box_original_i}")
        # print(f"\nUsing {self.order_function.description}")
        # print(f"λ: {order[0]:.4f}")
        # print('\n')
        # print('='*30)
        

        msg_file.write(
            f'# Initial order parameter: {" ".join([str(i) for i in order])}'
        )

        traj_file = os.path.join(self.exe_dir, f"{name}.{self.ext}")
        msg_file.write(f"# Trajectory file is: {traj_file}")
        # the settings we need to write in the lammps input
        if hasattr(self, "rgen"):
            seed = self.rgen.integers(0, 1e7)
        else:
            raise ValueError("Missing random generator!")
        input_settings = {
            "infretis_timestep": self.timestep,
            "infretis_nsteps": path.maxlen * self.subcycles,
            "infretis_subcycles": self.subcycles,
            "infretis_initconf": initial_conf,
            "infretis_name": name,
            "infretis_lammpsdata": self.input_files["data"],
            "infretis_temperature": self.temperature,
            "infretis_seed": seed,
        }
        # write the file run.input from lammps input template
        run_input = os.path.join(self.exe_dir, "run.inp")
        print(f'\t\t\t Input file:        run.inp')
        print(f'\t\t\t Trajectory file:   {name}.{self.ext}')

        #.-----------------------------------------------------------------------------
        #task update settings dictionary 
        # * NAME missing
        settings = {
            'steps_subcycles': self.subcycles,
            'reverse_velocities': reverse,
            'generate_vel': {'seed': seed, 'rescale': False},}
        # name = 'test'
        # settings['traj'] = os.path.join(self.exe_dir, '{}.lammpstrj'.format(name))
        # settings['order'] = 'order_{}.txt'.format(name)
        settings['or_path'] = os.path.dirname(self.exe_dir)
        settings['subcycles'] = self.subcycles
        settings['timestep'] = self.timestep
        settings['dimension'] = int(3)
        # settings['order-fix'] = self._make_order_fix(settings['order']) 
        #task: create input file for path propagation 
        #! Original 
        write_for_run(self.input_files["input"], run_input, input_settings)
        #! Modified 
        # self.create_lammps_md_input(system,self.input_files['input_retis'],run_input,settings)
        #.-----------------------------------------------------------------------------
        #task command to run lammps
        cmd         = self.lmp_command + ["-i", run_input]
        out_name    = os.path.join(self.exe_dir, "stdout.txt")
        err_name    = os.path.join(self.exe_dir, "stderr.txt")
        cwd         = self.exe_dir
        cmd2        = " ".join(cmd)
        #task fire off lammps
        # print('+'*30)
        # print(f'exe_dir: {self.exe_dir}')
        # print(f'input template: {self.input_files["input"]}')
        # print(f'input created: {run_input}')
        # print(f'System: {system.config}')
        # print(f'LAMMPS command: {cmd2}')
        # print(self.lmp_command)
        # print('+'*30)

        return_code             = None
        lammps_was_terminated   = False
        step_nr                 = 0
        #! Why are we running just one timestep? 
        with open(out_name, "wb") as fout, open(err_name, "wb") as ferr:
            exe = subprocess.Popen(
                cmd,
                stdin       = subprocess.PIPE,
                stdout      = fout,
                stderr      = ferr,
                shell       = False,
                cwd         = cwd,
                preexec_fn  = os.setsid,)
            # wait for trajectories to appear
            while not os.path.exists(traj_file):
                sleep(self.sleep)
                if exe.poll() is not None:
                    logger.debug("LAMMPS execution stopped")
                    logger.info("LAMMPS execution stopped")
                    msg_file.write("# LAMMPS execution stopped before trajectory file was created.")
                    break

            
            # frame_reader_initial = ReadAndProcessOnTheFly(traj_file, lammpstrj_reader)
            # frames_initial, _ = frame_reader_initial.read_and_process_content()
            # with open(traj_file, mode='r') as file_read:
            #     total_lines = sum(1 for line in file_read)
            print(f'\t\t\t LAMMPS running:    {exe.poll() is None}')
            # print(f'\t\t\t\t Initial frames in file:  {len(frames_initial)}')
            # print(f'\t\t\t\t Lines in traj file:      {total_lines}')
            
            # LAMMPS may have finished after last processing the files
            # or it may have crashed without writing to the files
            if exe.poll() is None or exe.returncode == 0:
                traj_reader = ReadAndProcessOnTheFly(
                    traj_file, lammpstrj_reader
                )
                # start reading on the fly as LAMMPS is still running
                # if it stops, perform one more iteration to read
                # the remaining content in the files.
                iterations_after_stop = 0
                step_nr = 0
                trajectory: list[np.ndarray] = []
                box_trajectory: list[np.ndarray] = []
                while exe.poll() is None or iterations_after_stop <= 1:
                    # print(f'\t\t\t\t running {exe.poll() is None}')
                    # print(f'\t\t\t\t\t iterations after stop: {iterations_after_stop}')
                    # we may still have some data in the trajectory
                    # so use += here
                    with open(traj_file, mode='r') as file_read:
                        total_lines = sum(1 for line in file_read)
                    # print(f'\t\t\t\t\t Lines in traj file:      {total_lines}')


                    frames = traj_reader.read_and_process_content()
                    # raise Exception('debug propagate')
                    trajectory += frames[0]
                    box_trajectory += frames[1]
                    # loop over the frames that are ready
                    # print(f'\t\t\t\t\t Length trajectory: {len(trajectory)}')
                    for frame in range(len(trajectory)):
                        # print(f'\t\t\t\t\t test print {step_nr} {len(trajectory)}')
                        # raise Exception('check why this is needed')
                        posvel = trajectory.pop(0)
                        if box_trajectory:
                            box = box_trajectory.pop()
                        else:
                            box = box_trajectory  # or handle the case when box_trajectory is empty
                        pos = posvel[:, :3]
                        vel = posvel[:, 3:]
                        # shift the box bounds
                        pos_, box, box_original, new_box = shift_boxbounds(pos, box)
                        # calculate order, check for crossings, etc
                        order = self.calculate_order(
                            system, xyz=pos, vel=vel, box=box_original #box=box_original
                        )
                        print(f'\t\t\t\t\t\t Step: {step_nr}, Order: {order[0]:.4f}')
                        if order[0] > 0.98:
                            raise Exception(f'Order parameter too high. Check msg-file: {msg_file}')

                        msg_file.write(
                            f'{step_nr} {" ".join([str(j) for j in order])}'
                        )
                        snapshot = {
                            "order": order,
                            "config": (traj_file, step_nr),
                            "vel_rev": reverse,
                        }
                        phase_point = self.snapshot_to_system(system, snapshot)
                        status, success, stop, add = self.add_to_path(
                            path, phase_point, left, right
                        )
                        # print(f'\t\t\t\t\t\t Status: {status}, Success: {success}, Stop: {stop}, Add: {add}')
                        if stop:
                            # process may have terminated since we last checked
                            if exe.poll() is None:
                                logger.debug("Terminating LAMMPS execution")
                                os.killpg(os.getpgid(exe.pid), signal.SIGTERM)
                                # wait for process to die, necessary for mpi
                                exe.wait(timeout=360)
                            logger.debug("LAMMPS propagation ended at %i. Reason: %s",step_nr,status,)
                            logger.info("LAMMPS propagation ended at %i. Reason: %s",step_nr,status,)
                            # exit while loop without reading additional data
                            iterations_after_stop = 2
                            lammps_was_terminated = True
                            break

                        step_nr += 1
                    sleep(self.sleep)
                    # print(f'\t\t\t\t\t For loop done')
                    # if LAMMPS finished, we run one more loop
                    if exe.poll() is not None and iterations_after_stop <= 1:
                        iterations_after_stop += 1
            
            # sleep(self.sleep)
            return_code = exe.returncode
            # print('\t\t\t' + '.'*30)
            # cp_traj_file = os.path.join(self.exe_dir, f"copy_{name}.{self.ext}")
            # shutil.copy(traj_file, cp_traj_file)
            # frame_reader_final = ReadAndProcessOnTheFly(cp_traj_file, lammpstrj_reader)
            # frames_final, _ = frame_reader_final.read_and_process_content()
            # with open(cp_traj_file, mode='r') as file_read:
            #     lines_of_traj = sum(1 for line in file_read)
            # print(f'\t\t\t LAMMPS running:        {exe.poll() is None}')
            # print(f'\t\t\t\t Final frames in file:  {len(frames_final)}')
            # print(f'\t\t\t\t Lines in traj file:    {lines_of_traj}')
            # print(f'\t\t\t Return code:           {return_code}')
            # print(f'\t\t\t Return is not None:    {return_code is not None}')
            # print(f'\t\t\t LAMMPS_was_terminated: {lammps_was_terminated}')
            if return_code != 0 and not lammps_was_terminated:
                logger.error(
                    "Execution of external program (%s) failed!",
                    self.description,
                )
                logger.error("Attempted command: %s", cmd2)
                logger.error("Execution directory: %s", cwd)
                logger.error(
                    "Return code from external program: %i", return_code
                )
                logger.error("STDOUT, see file: %s", out_name)
                logger.error("STDERR, see file: %s", err_name)
                msg = (
                    f"Execution of external program ({self.description}) "
                    f"failed with command:\n {cmd2}.\n"
                    f"Return code: {return_code}"
                )
                raise RuntimeError(msg)
        if (return_code is not None) and (
            return_code == 0 or lammps_was_terminated
        ):
            self._removefile(out_name)
            self._removefile(err_name)
        
        msg_file.write("# Propagation done.")
        energy_file = os.path.join(self.exe_dir, "log.lammps")
        # energy_file = os.path.join(self.exe_dir, "generate_vel.log")
        msg_file.write(f"# Reading energies from: {energy_file}")
        energy = read_energies(energy_file)

        if DEBUG:
            print('\t\t\t' + '.'*30)
            print(f'\t\t\t Read energies from:log.lammps')
            print(f'\t\t\t Steps done:        {(step_nr + 1) * self.subcycles}')
            print(f'\t\t\t Path updated with: {len(energy.get("KinEng", []))} elements')
            print(f'\t\t\t Success:           {success}')
            print(f'\t\t\t Status:            {status}')
        logger.info(f"Propagation finished after {(step_nr + 1) * self.subcycles} LAMMPS steps")
        logger.info(f"Updating path with {len(energy.get('KinEng', []))} elements")

        end = (step_nr + 1) * self.subcycles
        ekin: Union[np.ndarray, list[float]] = energy.get("KinEng", [])
        vpot: Union[np.ndarray, list[float]] = energy.get("PotEng", [])
        volume: Union[np.ndarray, list[float]] = energy.get("Volume", [])
        enthalpy: Union[np.ndarray, list[float]] = energy.get("Enthalpy", [])
        path.update_energies(ekin[:end], vpot[:end], enthalpy=enthalpy[:end], volume=volume[:end])
        
        print(f'\t\t\t Path length:        {path.length}\n') if DEBUG else None
        logger.info(f"Path length: {path.length}")
        # # .! check if we have enthalpy and volume
        # if "Volume" in energy and "Enthalpy" in energy:
        #     print('Enthalpy and Volume found in energy file')
        #     volume: Union[np.ndarray, list[float]] = energy.get("Volume", [])
        #     enthalpy: Union[np.ndarray, list[float]] = energy.get("Enthalpy", [])
        #     path.update_energies(ekin[:end], vpot[:end], enthalpy=enthalpy[:end], volume=volume[:end])
        # else:
        #     print('Enthalpy and Volume not found in energy file')
        #     path.update_energies(ekin[:end], vpot[:end])

        self._removefile(run_input)
        return success, status

    def _extract_frame(self, traj_file: str, idx: int, out_file: str) -> None:
        """Extract a frame from a trajectory to a new file."""
        # print('Func _extract_frame')
        id_type, pos, vel, box = read_lammpstrj(traj_file, idx, self.n_atoms,type_file=self.input_files["data"])
        write_lammpstrj(out_file, id_type, pos, vel, box)

    def _read_configuration(
        self, filename: str
    ) -> Tuple[
        np.ndarray, np.ndarray, Optional[np.ndarray], Optional[list[str]]
    ]:
        """Read a configuration (a single frame trajectory)."""
        # print('Func _read_configuration')
        id_type, pos, vel, box = read_lammpstrj(filename, 0, self.n_atoms, type_file=self.input_files["data"])
        pos_, box, box_original, box_new = shift_boxbounds(pos, box)
        # print(box)
        return pos, vel, box, None, box_original, box_new

    def _reverse_velocities(self, filename: str, outfile: str) -> None:
        """Reverse the velocities of a configuration."""
        # print('Func _reverse_velocities')
        id_type, pos, vel, box = read_lammpstrj(filename, 0, self.n_atoms, type_file=self.input_files["data"])
        vel *= -1.0
        write_lammpstrj(outfile, id_type, pos, vel, box)

    def modify_velocities(
        self, system: System, vel_settings: Dict[str, Any]
    ) -> Tuple[float, float]:
        """Modify the velocities of all particles.

        Args:
            system: The system whose particle velocities are to be modified.
            vel_settings: A dict containing
                'zero_momentum': boolean, if true we reset the linear momentum
                  to zero after generating velocities internally.

        Returns:
            A tuple containing:
                - dek: The change in kinetic energy as a result of
                    the velocity modification.
                - kin_new: The new kinetic energy of the system.

        Note:
            This method does **not** take care of constraints.
        """
        mass = self.mass
        # energy is in units kcal/mol which we want to convert
        # to units (g/mol)*Å^2/fs (units of m*v^2), the velocity
        # units of lammps.
        # using Unitful:
        #   uconvert((u"kcal/g")^0.5, 1u"Å/fs") = 48.88821290839617
        # so we need to scale the velocities by this factor
        if self.units == 'real':
            scale = 48.88821290839617   # units == real
        elif self.units == 'metal':
            # scale = 4802.13             # units == metal
            scale = 7.900322192455675e9             # units == metal
        pos = self.dump_frame(system)
        # print('Func modify_velocities')
        id_type, xyz, vel, box = read_lammpstrj(pos, 0, self.n_atoms, type_file=self.input_files["data"])
        kin_old = kinetic_energy(vel, mass)[0]
        vel, _ = self.draw_maxwellian_velocities(vel, mass, self.beta)
        # convert to correct units
        vel /= scale
        # reset momentum is not the default in LAMMPS
        if vel_settings.get("zero_momentum", False):
            vel = reset_momentum(vel, mass)

        conf_out = os.path.join(self.exe_dir, f"genvel.{self.ext}")
        write_lammpstrj(conf_out, id_type, xyz, vel, box)
        kin_new = kinetic_energy(vel, mass)[0]
        system.config = (conf_out, 0)
        system.ekin = kin_new
        if kin_old == 0.0:
            dek = float("inf")
            logger.debug(
                "Kinetic energy not found for previous point."
                "\n(This happens when the initial configuration "
                "does not contain energies.)"
            )
        else:
            dek = kin_new - kin_old
        return dek, kin_new

    def set_mdrun(self, md_items: Dict[str, Any]) -> None:
        """Set the executional directory for workers."""
        self.exe_dir = md_items["exe_dir"]

    #* ------------------------------------------------------------------------------- 
    #* ------------------------------------------------------------------------------- 
    # * Functions to add enthalpy to lammps run
    def modify_velocities_enthalpy(self, system, rgen, sigma_v=None, aimless=True,
                          momentum=False, rescale=None):
        """Modify velocities."""
        dek = None
        kin_old = system.ekin
        kin_new = None

        denthalp = None
        enth_old = None
        enth_new = None

        vol_old = None
        vol_new = None
        if aimless:
            logger.debug('Modifying velocities with LAMMPS.')
            name = 'generate_vel'
            if rgen:
                seed = self.rgen.integers(1, 2147483647 - 2)
                # Note: `random_integers` is inclusive for both
                # numbers. We don't like to have > 2**31 - 1 as a
                # possibility. For some reason, LAMMPS might also
                # die/hang for a seed equal to 2**31 - 1, so this is
                # why 2 is subtracted here, resulting in the range:
                # [1, 2147483646]
            else:
                seed = 1
            settings = {
                'steps_subcycles': 0,
                'reverse_velocities': False,
                'generate_vel': {'seed': seed, 'rescale': rescale},
            }
            # ............................
            mass = self.mass
            pos = self.dump_frame(system)
            id_type, xyz, vel, box = read_lammpstrj(pos, 0, self.n_atoms, type_file=self.input_files["data"])
            # 'generate_vel.lammpstrj'
            _, energy_read, _, enthalpy0, volume0, nparticles = self.run_lammps_enthalpy(system, settings, name)
            conf_out = os.path.join(self.exe_dir, f"genvel.{self.ext}")
            #? Are we using the right velocities and positions?
            conf_new = os.path.join(self.exe_dir, f"generate_vel.{self.ext}")
            id_type, xyz, vel, box = read_lammpstrj(conf_new, 0, self.n_atoms, type_file=self.input_files["data"])
            
            write_lammpstrj(conf_out, id_type, xyz, vel, box)
            kin_new = kinetic_energy(vel, mass)[0]
            system.config = (conf_out, 0)
            system.ekin = kin_new
            if kin_old == 0.0:
                dek = float("inf")
                logger.debug(
                    "Kinetic energy not found for previous point."
                    "\n(This happens when the initial configuration "
                    "does not contain energies.)"
                )
            else:
                dek = kin_new - kin_old
            # ............................
            enth_old    = enthalpy0
            vol_old     = volume0
            kin_new     = system.ekin
            enth_new    = system.enthalpy
            vol_new     = system.volume
            if DEBUG:
                print('\t 4. Modify Velocities enthalpy ' + '-'*10)
                print('\t\t\t' + f"Pos:' {str(pos).split('/')[-2]}/{str(pos).split('/')[-1]}")
                print('\t\t\t' + f"Shooting point: {str(conf_out).split('/')[-2]}/{str(conf_out).split('/')[-1]}")
                print('\t\t\t' + f'Data from lammps.log')
                # [print(f'{key}: {value[0]}') for key, value in energy_read.items()]
                # print('\n')
                print('\t\t\t\t' + f'Enthalpy0:{enth_old}')
                print('\t\t\t\t' + f'Volume0:  {vol_old}')
                print('\t\t\t\t' + f'Enthalpy: {enth_new}')
                print('\t\t\t\t' + f'Volume:   {vol_new}')
                print('\t\t\t\t' + f'Kinetic:  {kin_new}' + '\n')
            if kin_old is None:
                dek = float('inf')
            if enth_old is None:
                denthalp = float('inf')
            if vol_old is None:
                denthalp = float('inf')    
            else:
                dek = kin_new - kin_old
                denthalp = enth_new - enth_old
    
            return dek, kin_new, denthalp, vol_old, vol_new,nparticles
        else:
            raise ValueError(
                'LAMMPS only support the aimless velocity modification.'
            )

    def run_lammps_enthalpy(self, system, settings, name):
        """Execute LAMMPS.

        This method will handle input files, run LAMMPS and
        return some data after the run.

        Parameters
        ----------
        system : object like :py:class:`.System`.
            The system defines the initial state we are using.
        settings : dict
            This dict contains settings for creating the LAMMPS
            input file.
        name : string
            This string is used as a base name for some of the
            LAMMPS input scripts and output files.

        Returns
        -------
        out[0] : numpy.array
            The order parameters obtained during the run.
        out[1] : dict of numpy.arrays
            The energies, each dictionary key corresponds to a
            specific energy term.
        out[2] : string
            The name of the trajectory created by LAMMPS in this run.

        """
        print('\t 2. Run lammps enthalpy' + '-'*10) if DEBUG else None

        logger.debug('Adding input files for LAMMPS.')
        #* Things to do in this function:
        #task: add input files to the engine
        #task: get the dumpfile after the run
        #task: extract information from  dumpfile
        # cmd = shlex.split(self.lmp)
        # print('-'*30)
        # print(self.lmp)
        # print('-'*30)
        # raise ValueError('Test')
        #* .............................................................
        self.add_input_files(self.exe_dir)
        # Name the trajectory output:
        settings['traj'] = os.path.join(
            self.exe_dir, '{}.lammpstrj'.format(name)
        )
        settings['order'] = 'order_{}.txt'.format(name)
        settings['or_path'] = os.path.dirname(self.exe_dir)
        # Add the subcycles & timestep settings:
        settings['subcycles'] = self.subcycles
        settings['timestep'] = self.timestep
        # settings['dimension'] = int(self.settings['dimension'])
        settings['dimension'] = int(3)
        # Add the order-fix:
        settings['order-fix'] = self._make_order_fix(settings['order'])
        # Name the input script for LAMMPS:
        input_file = '{}.in'.format(name)
        script_file = os.path.join(self.exe_dir, input_file)
        
        if DEBUG:
            print('\t' + f'   Input path: {self.exe_dir}')
            print('\t' + f'   Input file: {input_file}' + '\n')
        #task remake input file write. Variables not recognized
        # raise ValueError('Test') 
        # Create the input file we will use or running LAMMPS:
        self.create_lammps_md_input(system,self.input_files['input_retis'],script_file,settings)
        # cmd = shlex.split(self.lmp)
        cmd = self.lmp

        cmd_arguments = [
            '-in', input_file,
            '-l', '{}.log'.format(name),
            '-screen', '{}.screen'.format(name)
        ]
        cmd.extend(cmd_arguments)
        logger.debug('Executing LAMMPS "%s".', name)   
        cmd_string = " ".join(cmd)
        cmd_string = " ".join(self.lmp_command + cmd_arguments)
        proc = subprocess.Popen([cmd_string],shell=True,cwd=self.exe_dir)
        proc.wait()
        
        logger.debug('Reading LAMMPS order parameters & energies after run.')
        
        # print('-'* 10)
        # print(f'Files in {self.exe_dir}:')
        # [print(f'--- {f_i}') for f_i in os.listdir(self.exe_dir)]
        # logger.info('Files in %s', self.exe_dir)
        # logger.info('%s',os.listdir(self.exe_dir))
        # print('-'* 20)
        # raise ValueError('Test generate vel')
        #? Where are we defining the order parameter file? 
        #? Can we recalculate from the position dump file?  
        # [print(f'-- {key}: {value}') for key, value in settings.items()]
        # if not os.path.exists(settings['order']):
        #     print(f'Order file not found: {settings["order"]}')
        #     raise FileNotFoundError(
        #         f'Order parameter file not found: {settings["order"]}'
        #     )
        order = self.read_order_parameters(settings['order'])
        # energy, my_data = self.read_energies_enthalpy(name,settings)
        file_energy = os.path.join(self.exe_dir, "generate_vel.log")
        # energy = read_energies(file_energy)
        energy, initial_data = self.read_energies_enthalpy(file_energy,settings)
        
        #? Initial Values
        # print('+.'*20)
        # [print(f'-{key}: {value[0]}') for key, value in initial_data.items()]
        # print('+.'*20)
        # raise ValueError('Initial data read')
        enthalpy0 = initial_data['Enthalpy'][0]
        volume0 = initial_data['Volume'][0]
        natoms = initial_data['Atoms'][0]
        #Task --------------------------------------------------
        #Task --------------------------------------------------
        #Task: read created file to get positions and velocities
        # Set the state of the system to the last point:
        system.order    = order[-1]
        system.ekin     = energy['KinEng'][-1]
        system.vpot     = energy['PotEng'][-1]
        system.enthalpy = energy['Enthalpy'][-1]
        system.volume   = energy['Volume'][-1]
        system.set_pos((settings['traj'], settings['steps_subcycles']))
        # system.particles.ekin = energy['KinEng'][-1]
        # system.particles.vpot = energy['PotEng'][-1]
        # system.particles.enthalpy = energy['Enthalpy'][-1]
        # system.particles.volume = energy['Volume'][-1]
        # system.particles.set_pos((settings['traj'], settings['steps_subcycles']))

        return order, energy, settings['traj'], enthalpy0, volume0, natoms

    def _propagate_from_enthalpy(self, path, initial_state, interfaces,
                  reverse=False):
        """
        Propagate the equations of motion with the external code.

        Parameters
        ----------
        path : object like :py:class:`.PathBase`
            This is the path we use to fill in phase-space points.
            We are here not returning a new path - this since we want
            to delegate the creation of the path to the method
            that is running `propagate`.
        initial_state : object like :py:class:`.System`
            The system object gives the initial state for the
            integration.
        interfaces : list of floats
            These interfaces define the stopping criterion.
        reverse : boolean, optional
            If True, the system will be propagated backward in time.

        Returns
        -------
        success : boolean
            This is True if we generated an acceptable path.
        status : string
            A text description of the current status of the propagation.

        """
        logger.debug('Running propagate with: "%s"', self.description)
        if reverse:
            logger.debug('Running backward in time.')
            name = 'trajB'
        else:
            logger.debug('Running forward in time.')
            name = 'trajF'
        logger.debug('Trajectory name: "%s"', name)
        # Also create a message file for inspecting progress:
        msg_file_name = os.path.join(self.exe_dir, 'msg-{}.txt'.format(name))
        logger.debug('Writing propagation progress to: %s', msg_file_name)
        msg_file = FileIO(msg_file_name, 'w', None, backup=False)
        msg_file.open()
        msg_file.write(
            '# Preparing propagation with {}'.format(self.description)
        )
        msg_file.write('# Trajectory label: {}'.format(name))

        system = initial_state.copy()
        logger.debug('Initial state: %s', system)
        # For storing LAMMPS settings:
        settings = {
            'steps_subcycles': path.maxlen * self.subcycles,
            'interfaces': interfaces,
            'reverse_velocities': reverse != system.vel_rev,
        }

        if settings['reverse_velocities']:
            logger.debug('Reversing velocities in initial config.')
        system.set_vel(reverse)

        # Propagate from the current point:
        msg_file.write('# Interfaces: {}'.format(interfaces))
        msg_file.write(
            '# Running LAMMPS in folder: {}'.format(self.exe_dir)
        )
        # order, energy, traj,_,_,_ = self.run_lammps(system, settings, name)
        order, energy, traj, _, _, _ = self.run_lammps_enthalpy(system, settings, name)
        if DEBUG:
            print('.'*15)
            print(f'Propagating with LAMMPS, filename: {name}')
            print('Done running '+str(name)+'\n')
        msg_file.write('# Done running LAMMPS, adding points to path.')
        for i, orderi in enumerate(order[1:]):
            phase_point = system.copy()
            phase_point.order = orderi
            phase_point.particles.ekin = energy['KinEng'][i]
            phase_point.particles.vpot = energy['PotEng'][i]
            phase_point.particles.enthalpy = energy['Enthalpy'][i]
            phase_point.particles.volume = energy['Volume'][i]
            phase_point.particles.set_pos((traj, i * self.subcycles))
            phase_point.particles.set_vel(reverse)
            status, success, stop, _ = self.add_to_path(
                path,
                phase_point,
                interfaces[0],
                interfaces[-1]               
            ) 
            if stop:
                break

        msg_file.write('# Propagation with LAMMPS all done.')
        msg_file.close()
        self._removefile(name)

        return success, status

    def read_order_parameters(self, ordername):
        """Read order parameters as calculated by LAMMPS.

        We assume here that these can be found in the current execute
        directory in a file named `ordername`, and further that they
        contain the step number in the first column, followed by the
        order parameters in following columns.

        """
        orderfile = os.path.join(self.exe_dir, ordername)
        order = np.loadtxt(orderfile, ndmin=2)
        # Removing the first column, as this is not an order parameter,
        # but the step number in the simulation. The usage of deleting
        # along axis=1 is the motivation for forcing ndim=2 above.
        order = np.delete(order, 0, 1)
        return order

    def read_energies_enthalpy(self, name,settings):
        """Read energies obtained in a LAMMPS run.

        Here, we assume that the energies can be found in a log file
        in the current execute directory.

        """
        # logfile = os.path.join(self.exe_dir, '{}.log'.format(name))
        data = self.read_lammps_log(name,settings)
        # print(f'data[energy] keys: {list(data["energy"].keys())}')
        # print(f'data[my_data] keys: {list(data["my_data"].keys())}')
        # raise ValueError('Test read energies enthalpy')
        return data['energy'], data['my_data']

    def _make_order_fix(self, ordername):
        """Create a LAMMPS fix for the order parameter.

        Note that we here make LAMMPS also output for step zero.

        """
        order_settings = read_lammps_input(
            os.path.join(self.input_path, self.input_files['order'])
        )
        ops = ['$(step)']
        for key, val in order_settings:
            if key == 'variable':
                ops.append('${{{}}}'.format(val.strip().split()[0]))
        txt = [
            ORDER_HACK.format(' '.join(ops), ordername),
            ORDER_FIX.format(self.subcycles, ' '.join(ops), ordername),
        ]

        return txt

    def add_input_files(self, dirname):
        """Add required input files to a given directory.

        Parameters
        ----------
        dirname : string
            The path to the directory where we want to add the files.

        """
        for _, filepathi in self.input_files.items():
            basename = os.path.basename(filepathi)
            dest = os.path.join(dirname, basename)
            if not os.path.isfile(dest):
                logger.debug('Adding input file "%s" to "%s"',
                             basename, dirname)
                self._copyfile(filepathi, dest)

    def create_lammps_md_input(self,system, infile, outfile, settings):
        """Create MD input file for LAMMPS.

        We will here write to a new file, by appending text to the
        given template.

        Parameters
        ----------
        system : object like :py:class:`.System`
            The system contains the current particle state, and
            this determines the initial configuration and if we
            are to modify velocities in some way (e.g. reversing
            them before running or drawing new ones).
        infile : string
            Path to a file which contains the LAMMPS settings.
        settings : dict
            The settings we are going to use for creating the
            LAMMPS file.

        Returns
        -------
        out : list of strings
            The LAMMPS commands written to the output file.

        """
        new_lines = ['', '### Added by PyRETIS ##################################', '']
        # Add reading of initial configuration:
        config = system_to_lammps(
            system,
            settings['reverse_velocities'],
            settings['dimension'],
            settings['or_path'],
            settings['subcycles'],
        )
        if config:
            new_lines += config
        # Update the thermo output from LAMMPS:
        new_lines.append('')
        new_lines.append('### PyRETIS requested the following thermo output ###')
        new_lines.append(THERMO_STYLE)
        new_lines.append('thermo {}'.format(settings['subcycles']))
        new_lines.append('run 0')  #### LINE EDITED #####
        new_lines.append('variable E            equal etotal')  #### LINE EDITED #####
        new_lines.append('variable E0           equal $E')  #### LINE EDITED #####
        new_lines.append('variable SET_ENERGY   equal "v_E0"')  #### LINE EDITED #####
        new_lines.append('print "The system E0 is ${SET_ENERGY}"')  #### LINE EDITED #####
        ranseed = random.randint(1, 1000)
        #new_lines.append('variable ranf equal random(-0.12,0.12,'+str(ranseed)+')') # It gives a max of change of ~< 2.5% on lx or ly or lz 
        new_lines.append('variable ranf         equal random(-0.00751342,0.00729131,'+str(ranseed)+')') 
        new_lines.append('variable ran          equal $(v_ranf)')
        new_lines.append('variable V0           equal ${vol}') 
        new_lines.append('variable volmax       equal $(191362.5)')  #volmax is V0 at 600K
        new_lines.append('variable lnvn         equal $(ln(v_V0)+ v_ran*ln(v_volmax))')
        new_lines.append('variable vn           equal $(exp(v_lnvn)) ')
        new_lines.append('variable boxn         equal $(v_vn^(1/3))')
        new_lines.append('variable box          equal $(v_V0^(1/3))')
        new_lines.append('variable ratio        equal $(v_boxn/v_box)')
        
        new_lines.append('reset_timestep        0')  #### LINE EDITED #####
        #new_lines.append('fix mean_nreac all ave/time 100 5 {} v_density_cluster'.format(settings['subcycles']))
        #new_lines.append('variable reac_void equal f_mean_nreac')
        # Add randomization of velocities, if requested:
        if len(_add_generate_vel(settings))>0 :  #### EDITED
            new_lines.append('change_box all x scale ${ratio} y scale ${ratio} z scale ${ratio} remap units box')
        new_lines += _add_generate_vel(settings)
        # Add storing of the LAMMPS trajectory:
        new_lines += _add_traj_dump(settings)
        # Add order parameter calculation:
        new_lines += _add_order_fix(settings)
        # Add stopping condition(s):
        new_lines += _add_stopping_condition(settings)
        # Add the number of steps to run:
        new_lines.append('')
        new_lines.append('### Requested steps by PyRETIS ######################')
        new_lines.append('run {}'.format(settings['steps_subcycles'])) 
        # Add "clean-up" to the LAMMPS file:
        new_lines.append('')
        new_lines.append('### PyRETIS clean up ################################')
        new_lines.append(TRAJ_UNDUMP)
        add_to_lammps_input(infile, outfile, new_lines)
        return new_lines

    def read_lammps_log(self,filename,settings):  ### EDITED  I added settings, and everything that depends on it
        """Read some info from a LAMMPS log file.

        In particular, this method is used to read the thermodynamic
        output from a simulation (e.g. potential and kinetic energies).

        Parameters
        ----------
        filename : string
            The path to the LAMMPS log file.

        Returns
        -------
        out : dict
            A dict containing the data we found in the file.

        """
        energy_list, temp_list = [],[]
        energy_keys = []
        my_data_keys = []
        energy_data = {}
        my_data = {}
        read_energy = False
        initial_cycle = True
        with open(filename, 'r') as logfile:
            for lines in logfile:
                #if lines.startswith('Step'):
                if 'Step' in lines:
                    # Assume that this is the start of the thermo output.
                    energy_keys = [i.strip() for i in lines.strip().split()]
                    my_data_keys = [i.strip() for i in lines.strip().split()]
                    for key in energy_keys:
                        # Note: This will discard the previously read
                        # thermodynamic data. This is because we only want
                        # to read the final section of thermodynamic data,
                        # which, by construction of the LAMMPS input file,
                        # correspond to the output of the MD run.
                        energy_data[key] = []
                        if initial_cycle:
                            my_data[key] = []               
                    read_energy = True
                    continue
                if lines.startswith('Loop time'):
                    # Assume this marks the end of the thermo output.
                    read_energy = False
                    energy_keys = [] 
                    my_data_keys= []
                    continue
                if read_energy and energy_keys:
                    # Assume that we are reading energies.
                    try:
                        data = [float(i) for i in lines.strip().split()]
                    except ValueError:
                        # Some text has snuck into the thermo output,
                        # ignore it:
                        continue
                    for key, value in zip(energy_keys, data):
                        if key == 'Step':
                            energy_data[key].append(int(value))  
                            my_data[key].append(int(value))
                        else:
                            energy_data[key].append(value)
                            my_data[key].append(value)
                            if key == 'TotEng':
                                if energy_data['TotEng'] !=[] :
                                    energy_list.append(energy_data['TotEng']) 
                                    temp_list.append(energy_data['Temp']) 
                    initial_cycle = False        
                    
        for key, val in energy_data.items():
            energy_data[key] = np.array(val)
        for key, val in my_data.items():
            my_data[key] = np.array(val) 
    
        out = {'energy': energy_data,'my_data': my_data}
        return out

    def set_file_type(self, file_path:str) -> None:
        """Set the path to the initial system file to get atom types."""
        self.file_type      = Path(file_path)

    # def get_atom_types(self,n_atoms) -> np.ndarray:
    #     """Get the atom type for each particle if it is not included
    #     in trajectory dump file"""
    #     # initial_system_file = Path('/home/hreyesp1/scratch16-mfalk1/homero/infRETIS/MgAl/lammps_input') / 'lammps.data'
    #     # initial_system_file = Path(self.file_type) 
    #     posvel              = np.genfromtxt(self.file_type, skip_header=17, max_rows=n_atoms)   
        
    #     return posvel[:, :2].astype(int)