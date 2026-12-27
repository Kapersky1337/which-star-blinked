from data import *
def digest(v):return hashlib.sha256(np.ascontiguousarray(v,dtype='<f8').tobytes()).hexdigest()
def hashes():return dict(time=digest(t),quality=digest(q),flux=digest(a),positions=digest(np.array([A,B]).round(7)))
if __name__=='__main__':
 import json
 Path('fingerprint.json').write_text(json.dumps(hashes(),indent=2)+'\n')
