"""Provenance lines that the recording scripts in quantum/ print at the top of their records in results/.

A record in results/ is the unedited output of its command, so the command has to print its own provenance: the UTC
date, the command line, the atomforge commit and the host.
"""
import datetime
import os
import platform
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def commit():
    """Short hash of the checkout's HEAD, flagged when the files under quantum/ differ from it."""
    try:
        rev = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
        if subprocess.run(["git", "-C", HERE, "diff", "--quiet", "HEAD", "--", "."]).returncode != 0:
            rev += " with local changes in quantum/"
    except (OSError, subprocess.CalledProcessError):
        rev = "unknown (not a git checkout)"
    return rev


def command():
    """The command line as it was typed, apart from shell redirections, which the script cannot see."""
    args = [os.path.basename(sys.executable), os.path.relpath(sys.argv[0])] + sys.argv[1:]
    return " ".join(shlex.quote(a) for a in args)


def host():
    model = ""
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    model = " (%s)" % line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    return "%d cores%s, %s %s" % (os.cpu_count() or 0, model, platform.system(), platform.release())


def header():
    """Two comment lines: date, command and commit; host."""
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
    return "# Date: %s. Command: %s. atomforge commit %s.\n# Host: %s." % (now, command(), commit(), host())
