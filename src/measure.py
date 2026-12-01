"""Run a command and record wall time and peak RSS of the child (ru_maxrss of RUSAGE_CHILDREN). usage: measure.py out.json -- cmd..."""
import sys,json,time,subprocess,resource
out=sys.argv[1]; cmd=sys.argv[sys.argv.index('--')+1:]; t=time.time(); r=subprocess.run(cmd)
json.dump(dict(cmd=' '.join(cmd),returncode=r.returncode,wall_s=round(time.time()-t,1),peak_rss_mb=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1024,1)),open(out,'w'),indent=1)
