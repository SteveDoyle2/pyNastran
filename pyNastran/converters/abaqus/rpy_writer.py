import os
import sys
import argparse
from typing import Optional

#from ??? import write_include

def write_rpy_file(fname_model, jobname, fname_user_subroutine=None, include=None):
    if fname_user_subroutine is None:
        fname_user_subroutine = ''

    model_name = os.path.basename(fname_model).rsplit('.', 1)[0]

    nprocessors = 1

    lines = ['from abaqus import *\n',
             'from abaqusConstants import *\n',
             'session.Viewport(name="Viewport: 1", origin=(0.0, 0.0), width=300.0, height=100.0)\n'
             'from caeModules import *\n',
             'from driverUtils import executeOnCaeStartup\n',
             'executeOnCaeStartup()\n',
             'Mdb()\n',
             'mdb.Model(name="%s",modelType=STANDARD_EXPLICIT)\n' % (model_name),
             'a = mdb.models["%s"].rootAssembly\n' % (model_name),
             'mdb.models["%s"].setValues(noPartsInputFile=ON)\n' % (model_name),
             'import job\n',
             'mdb.models["%s"].keywordBlock.synchVersions(storeNodesAndElements=False)\n' % (model_name)]
    if include is not None:
        include_lines = 'r"""\n'
        #for fname in include:
            #include_lines += write_include(fname)
        include_lines += '"""'
        lines.append('mdb.models["%s"].keywordBlock.insert(0, %s)\n' % (model_name, include_lines))

    indent = '        '
    lines.extend(['mdb.Job(name="%s", model="%s",\n' % (jobname, model_name),
                  '%sdescription="", type=ANALYSIS, atTime=None, waitMinutes=0, waitHours=0,\n' % (indent),
                  '%squeue=None, memory=90, memoryUnits=PERCENTAGE, getMemoryFromAnalysis=True,\n' % (indent),
                  '%sexplicitPrecision=SINGLE, nodalOutputPrecision=SINGLE, echoPrint=ON,\n' % (indent),
                  '%smodelPrint=ON, contactPrint=ON, historyPrint=ON,\n' % (indent),
                  '%suserSubroutine=r"%s",\n' % (indent, fname_user_subroutine),
                  '%sscratch="", resultsFormat=ODB, parallelizationMethodExplicit=DOMAIN,\n' % (indent),
                  '%snumDomains=1, activateLoadBalancing=False, multiprocessingMode=DEFAULT,\n' % (indent),
                  '%snumCpus=%i)\n' % (indent, nprocessors),
                  'mdb.jobs["%s"].submit(consistencyChecking=OFF)\n' % (jobname),
                  'import sys\n',
                  'sys.exit()\n'])
    return lines

def cmd_line(argv: Optional[list[str]]=None) -> None:
    """Interface for spawn_abaqus"""
    if argv is None:  # pragma: no cover
        argv = sys.argv
    from pyNastran import __version__
    parser = argparse.ArgumentParser(prog='spawn_abaqus',
                                     description='Writes an Abaqus rpy file to run a job')
    parser.add_argument('MODEL_INP', help='the abaqus.inp file')
    parser.add_argument('JOBNAME', help='the job name')
    parser.add_argument('--rpy', dest='rpy_filename', default=None,
                        help='defines the rpy file to write (default=JOBNAME.rpy)')
    parser.add_argument('--user', default=None, help='defines a user subroutine')
    parser.add_argument('-v', '--version', action='version', version=str(__version__))
    args = parser.parse_args(argv[1:])

    rpy_filename = args.rpy_filename
    if rpy_filename is None:
        rpy_filename = args.JOBNAME + '.rpy'
    lines = write_rpy_file(args.MODEL_INP, args.JOBNAME,
                           fname_user_subroutine=args.user, include=None)
    with open(rpy_filename, 'w') as rpy:
        rpy.writelines(lines)
    print('rpy_filename =', rpy_filename)

if __name__ == '__main__':  #pragma: no cover
    cmd_line()
