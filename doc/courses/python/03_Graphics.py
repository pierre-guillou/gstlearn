import gstlearn as gl

gl.defineDefaultSpace(gl.ESpaceType.RN, 2)

mydb = gl.Db.createFillRandom(ndat=30, nvar=3)
mypoly = gl.Polygons.createFromDb(mydb, dilate=0.05)

mymodel = gl.Model.createFromParam(gl.ECov.CUBIC, 10, 1, 1.5)
cova = mymodel.getCovAniso(0)

nx = [70, 25]
dx = [1, 2]
x0 = [-40, 20]
mygrid = gl.DbGrid.create(nx, dx, x0)

err = gl.simtub(None, mygrid, mymodel, None, 2)

mygrid["sel"] = 1.0 - (mygrid["x1"] > 0) * (mygrid["x1"] < 15) * (mygrid["x2"] > 40) * (
    mygrid["x2"] < 50
)
mygrid.setLocator("sel", gl.ELoc.SEL)

mypoint = gl.Db()
mypoint.resetSamplingDb(mygrid, 0.01)
mypoint.display()

mypoly = gl.Polygons.createFromDb(mypoint)

mygridr = gl.DbGrid.create(nx, dx, x0, [20, 0])
err = gl.simtub(None, mygridr, mymodel, nbsimu=2)

mypointr = gl.Db()
mypointr.resetSamplingDb(mygridr, 0.01)
mypolyr = gl.Polygons.createFromDb(mypointr)
