import lzma

def read_s6(path):
    if path.endswith('.xz'):
        data = lzma.open(path,'rb').read()
    else:
        data = open(path,'rb').read()
    # sparse6 may contain multiple graphs / newlines; take first line starting with ':'
    for line in data.splitlines():
        line=line.strip()
        if line.startswith(b'>>sparse6<<:'):
            return decode_s6(line[len(b'>>sparse6<<'):])
        if line.startswith(b':'):
            return decode_s6(line)
    raise ValueError(f'no sparse6 in {path}')

def decode_s6(s):
    assert s[0:1]==b':'
    s=s[1:]
    vals=[b-63 for b in s]
    if vals[0]<63:
        n=vals[0]; rest=vals[1:]
    elif vals[1]<63:
        n=(vals[1]<<12)|(vals[2]<<6)|vals[3]; rest=vals[4:]
    else:
        n=0
        for i in range(2,8): n=(n<<6)|vals[i]
        rest=vals[8:]
    k=max(1,(n-1).bit_length())
    # bitstream
    total_bits=len(rest)*6
    def getbit(pos):
        byte=rest[pos//6]
        return (byte>>(5-(pos%6)))&1
    edges=[]
    v=0; pos=0
    while pos+1+k<=total_bits:
        b=getbit(pos); pos+=1
        x=0
        for _ in range(k):
            x=(x<<1)|getbit(pos); pos+=1
        if b: v+=1
        if x>v:
            v=x
        elif x<n and v<n:
            edges.append((x,v))
        if v>=n: break
    return n,edges

if __name__=='__main__':
    import sys
    n,e=read_s6(sys.argv[1])
    deg=[0]*n
    for a,b in e:
        deg[a]+=1; deg[b]+=1
    from collections import Counter
    print('n',n,'edges',len(e),'deg min/max',min(deg),max(deg),Counter(deg).most_common(10))
