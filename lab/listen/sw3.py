import sys;sys.path.insert(0,'/home/user/resonancepiece/lab')
import sound as Z;Z.L.CW='/tmp/claude-0/s/797265838617/scratchpad/mpc';a=sys.argv
Z.render(a[2],a[3],a[4],int(a[5])) if a[1]=='render' else Z.mix(a[2],a[3],a[4:])
