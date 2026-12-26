from verify import check,read
rows=read('brackets.json')
bad=[None,[],rows,rows[0][:-1],[3,'RPY',True,2,3],[4,'Oseen',2,1,9],
     [0,'RPY',1,2,3],[3,'Stokes',1,2,3],[4,'RPY',1,2,0],
     [True,'Oseen',1,2,10],[6,'RPY',1.0,2,3],[129,'RPY',1,2,5]]
for n,model,l,h,d in rows[:8]:
    bad.extend([[n,model,l-2,h-2,d],[n,model,l+2,h+2,d],
                [n,'RPY' if model=='Oseen' else 'Oseen',l,h,d]])
for z in bad:
    try:check(z)
    except ValueError:continue
    raise ArithmeticError('accepted invalid bracket')
print(len(bad),'invalid, shifted or swapped brackets rejected')
