import subprocess


def obabel(in_format, out_format, data):
    """Convert `data` between two file formats with OpenBabel, e.g. "xyz" to "sdf"."""
    proc = subprocess.run(
        ["obabel", f"-i{in_format}", f"-o{out_format}"],
        input=(data + "\n").encode(),
        capture_output=True,
    )
    return proc.stdout.decode()
