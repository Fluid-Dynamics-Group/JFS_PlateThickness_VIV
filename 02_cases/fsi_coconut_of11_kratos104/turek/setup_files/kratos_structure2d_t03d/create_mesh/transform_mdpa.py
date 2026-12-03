"""
Transform flag.mdpa from 0.2D (h=0.02m) to 0.3D (h=0.03m) flap thickness.

Transformation:
  new_y = 0.2 + (old_y - 0.2) * 1.5   (scales half-thickness 0.01 -> 0.015)
  For nodes on the cylinder surface (x < 0.251):
      new_x = 0.2 + sqrt(0.05^2 - (new_y - 0.2)^2)
"""
import math
import re
import sys

CYL_X, CYL_Y, CYL_R = 0.2, 0.2, 0.05
SCALE = 1.5          # half-thickness ratio: 0.015 / 0.01
CYL_THRESH = 0.251   # nodes with x < this are on the cylinder surface

def transform_node(x, y, z):
    new_y = CYL_Y + (y - CYL_Y) * SCALE
    dy = new_y - CYL_Y
    if x < CYL_THRESH:
        disc = CYL_R**2 - dy**2
        new_x = CYL_X + math.sqrt(max(disc, 0.0))
    else:
        new_x = x
    return new_x, new_y, z


def transform_mdpa(src_path, dst_path):
    node_re = re.compile(
        r'^(\s*\d+\s+)(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)(.*)$'
    )
    in_nodes = False
    lines_out = []

    with open(src_path, 'r') as f:
        for line in f:
            if line.strip() == 'Begin Nodes':
                in_nodes = True
                lines_out.append(line)
                continue
            if line.strip() == 'End Nodes':
                in_nodes = False
                lines_out.append(line)
                continue
            if in_nodes:
                m = node_re.match(line)
                if m:
                    prefix, xs, ys, zs, suffix = m.groups()
                    x, y, z = float(xs), float(ys), float(zs)
                    nx, ny, nz = transform_node(x, y, z)
                    lines_out.append(f'{prefix}{nx:.12f}\t {ny:.12f}\t {nz:.12f}{suffix}\n')
                    continue
            lines_out.append(line)

    with open(dst_path, 'w') as f:
        f.writelines(lines_out)

    print(f'Transformed {src_path} -> {dst_path}')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        print(f'Usage: {sys.argv[0]} <input.mdpa> <output.mdpa>')
        sys.exit(1)
    transform_mdpa(sys.argv[1], sys.argv[2])
