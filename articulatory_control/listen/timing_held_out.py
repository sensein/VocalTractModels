import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); exec(open('/root/prac/fitw.py').read().split("if __name__")[0])
HELD=[i for i in range(120,220) if sum(len(w[1]) for w in KK[i]['words'])<=17][:16]
if __name__=='__main__':
    from multiprocessing import get_context
    R=[]
    with get_context('spawn').Pool(4) as p:
        for r in p.imap(one,[(i,{}) for i in HELD],chunksize=1): R.append(r); pickle.dump((HELD,R),open('/root/prac/held.pkl','wb'))
    print('controller, held out',score(R))
    ru=lambda rate:[(lambda q,w:(*ttsdur.matched(q,w),lens(timing(w,rate=rate)[0]),0))(KK[i],words_(KK[i])) for i in HELD]
    for r in (1.25,.85): print('rule table',r,score(ru(r)))
