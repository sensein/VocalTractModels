from compare import *
sweep({'ours':('ours',{}),'ours, walls push air':('ours',dict(move=1.)),'VTs':('v',{}),'noise x.2':('v',dict(noise=2e-9)),'x5':('v',dict(noise=5e-8)),'dyn as coded':('v',dict(dyn=1)),'windpipe':('v',dict(trachea=1)),'walls radiate':('v',dict(wallrad=1)),'16k':('v',dict(fs=16000)),'peak .1':('v',dict(ap=.1))},'/root/prac/v2.pkl',kinds=('prac','film'))
