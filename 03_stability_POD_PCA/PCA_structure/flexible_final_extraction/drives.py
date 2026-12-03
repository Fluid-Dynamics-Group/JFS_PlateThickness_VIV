"""Where the runs live now.

The ubuntu_system USB disk is mounted as /media/iman/Expansion, Expansion2 or
Expansion3 depending on plug-in order (it moved twice in Sept 2026), so it is
found by filesystem UUID instead of by mount name.
"""
import subprocess

UUID = "00EC-1E5F"


def ubuntu_system():
    """Mount point of the ubuntu_system disk + '/ubuntu_system'."""
    out = subprocess.run(["findmnt", "-n", "-o", "TARGET", "-S", f"UUID={UUID}"],
                         capture_output=True, text=True).stdout.split()
    if not out:
        raise RuntimeError(f"ubuntu_system disk (UUID {UUID}) is not mounted")
    return out[0] + "/ubuntu_system"


EXP = ubuntu_system()
UP90 = "/home/iman/openfoam2d_kratos_structure2d_t03d_UP90"   # runs on the NVMe
UP30 = f"{EXP}/openfoam2d_kratos_structure2d_t03d_UP30"      # continued to 45 s there
# symlink view merging UP90's live and archived time dirs (see build_field_view.sh there);
# field readers (ParaView) use this, pickle readers use UP90
UP90_FIELDS = UP90 + "_view"
