from coconut.coupling_components.solver_wrappers.kratos_structure.kratos_structure import SolverWrapperKratosStructure
from coconut import tools

import os
from subprocess import run, PIPE


def create(parameters):
    return SolverWrapperKratosStructure104(parameters)


class SolverWrapperKratosStructure104(SolverWrapperKratosStructure):
    version = '104'

    def __init__(self, parameters):
        super().__init__(parameters)
        self.env = tools.get_solver_env(__name__, self.working_directory)
        self.check_software()

    def check_software(self):
        """Override parent's check_software() to handle 2-digit major versions (10.x)."""
        with open('check_software.py', 'w') as f:
            f.write('import KratosMultiphysics\n'
                    'from KratosMultiphysics import StructuralMechanicsApplication\n')
        process = run('python3 check_software.py', stdout=PIPE, stderr=PIPE,
                      encoding='utf-8', shell=True, env=self.env)
        os.remove('check_software.py')
        if process.returncode != 0:
            raise RuntimeError(
                'KratosMultiphysics not loaded properly. Check if the solver load commands '
                'for the "machine_name" are correct in solver_modules.py.\n'
                f'stderr: {process.stderr}')

        # The 5th stdout line contains "Multi-Physics 10.4.0-..." for Kratos 10.x.
        # Parent uses [0:3:2] which gives '1.' for '10.4' — wrong for 2-digit majors.
        # Fix: join the first two dot-separated tokens (e.g. '10' + '4' = '104').
        lines = process.stdout.splitlines()
        line = lines[4] if len(lines) > 4 else ''
        if 'Multi-Physics' not in line:
            raise RuntimeError(
                f'Cannot parse Kratos version from output. Expected "Multi-Physics" on line 5.\n'
                f'Got: {repr(line)}\nFull stdout:\n{process.stdout}')

        stripped_version = line.split('Multi-Physics ')[1]
        parts = stripped_version.split('.')
        version = parts[0] + parts[1]  # '10' + '4' → '104'

        if version != self.version:
            raise RuntimeError(
                f'Kratos 10.4 should be loaded! '
                f'Currently, Kratos {stripped_version} is loaded. '
                f'Check solver load commands for "machine_name" in solver_modules.py.')
