"""Render the exported structural case with the locally installed PyMOL Python.
Run after structural_case.py. Writes PNG figures and an interactive .pse session.
"""
from pathlib import Path
import json
import pymol
from pymol import cmd
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/structural_case'
pymol.finish_launching(['pymol','-cq'])
cmd.reinitialize()
cmd.bg_color('white')
cmd.set('orthoscopic',1)
cmd.set('ray_shadows',0)
cmd.set('ambient',0.55)
cmd.set('specular',0.15)
cmd.set('antialias',2)
cmd.set('ray_opaque_background',1)
cmd.set('depth_cue',0)
cmd.set('cartoon_fancy_helices',1)
cmd.set('label_color','black')
cmd.set('label_size',22)
cmd.set('label_outline_color','white')
cmd.set('stick_radius',0.18)
cmd.set_color('member_a',[0.0,0.52,0.62])
cmd.set_color('member_b',[0.87,0.27,0.49])
cmd.set_color('stage_two',[0.88,0.55,0.08])
for arm in ('a','b'):
 for stage in ('cp2','cp3'):
  name=f'{arm}_r0_{stage}'
  cmd.load(str(OUT/'poses'/f'{name}_protein.pdb'),name+'_protein')
  cmd.load(str(OUT/'poses'/f'{name}_ligand.mol'),name+'_ligand')
  cmd.color('gray80',name+'_protein')
  cmd.color('member_'+arm,name+'_ligand')
cmd.hide('everything','all')
cmd.disable('all')


def pocket(protein, ligands):
    cmd.enable(protein)
    cmd.show('cartoon',protein)
    cmd.set('cartoon_transparency',0.65,protein)
    sel=f'byres ({protein} within 4.0 of ({ligands}))'
    cmd.show('lines',sel)
    cmd.set('line_width',1.0)
    cmd.color('gray65',sel)


def scene(name, stage):
    cmd.disable('all'); cmd.hide('everything','all')
    a=f'a_r0_{stage}_ligand'; b=f'b_r0_{stage}_ligand'
    pocket(f'a_r0_{stage}_protein',a)
    for obj,color,radius in [(a,'member_a',0.23),(b,'member_b',0.11)]:
        cmd.enable(obj); cmd.show('sticks',obj); cmd.color(color,obj)
        cmd.set('stick_radius',radius,obj)
        cmd.set('stick_transparency',0.45 if obj == a else 0.0,obj)
    cmd.show('spheres',a+' and index 2')
    cmd.set('sphere_scale',0.25,a+' and index 2')
    cmd.orient(a); cmd.turn('x',20); cmd.turn('y',-15)
    cmd.zoom(a,5.0)
    cmd.scene(name,'store')
    cmd.png(str(OUT/f'{name}.png'),1000,850,dpi=300,ray=1)

scene('01_checkpoint2','cp2')
scene('02_checkpoint3','cp3')
cmd.disable('all'); cmd.hide('everything','all')
a='a_r0_cp2_ligand'; b='a_r0_cp3_ligand'
pocket('a_r0_cp3_protein',a+' or '+b)
for obj,color in [(a,'stage_two'),(b,'member_a')]:
    cmd.enable(obj); cmd.show('sticks',obj); cmd.color(color,obj); cmd.set('stick_radius',0.20,obj)
    cmd.set('stick_transparency',0.0,obj)
    cmd.show('spheres',obj+' and index 2'); cmd.set('sphere_scale',0.25,obj+' and index 2')
cmd.orient(a+' or '+b); cmd.turn('x',25); cmd.turn('y',-10)
cmd.zoom(a+' or '+b,5)
cmd.scene('03_stage_change','store')
cmd.png(str(OUT/'03_stage_change.png'),1000,850,dpi=300,ray=1)
# A close view with real atom positions; graph names retained in the audit data.
cmd.disable('all'); cmd.hide('everything','all')
cmd.enable('a_r0_cp3_ligand'); cmd.show('sticks','a_r0_cp3_ligand')
cmd.color('member_a','a_r0_cp3_ligand and elem C')
cmd.color('blue','a_r0_cp3_ligand and elem N')
cmd.color('red','a_r0_cp3_ligand and elem O')
cmd.color('yellow','a_r0_cp3_ligand and elem S')
cmd.show('spheres','a_r0_cp3_ligand and index 2')
cmd.set('sphere_scale',0.3)
cmd.label('a_r0_cp3_ligand and index 2','"C48: R (requested S)"')
cmd.orient('a_r0_cp3_ligand'); cmd.zoom('a_r0_cp3_ligand',3)
cmd.scene('04_stereocentre','store')
cmd.png(str(OUT/'04_stereocentre.png'),1200,850,dpi=300,ray=1)
cmd.scene('02_checkpoint3','recall')
cmd.set('scene_buttons',1)
cmd.deselect()
cmd.save(str(OUT/'CHEMBL3633801_case.pse'))

font='/System/Library/Fonts/Helvetica.ttc'
def ft(size): return ImageFont.truetype(font,size)
canvas=Image.new('RGB',(3000,1280),'white'); draw=ImageDraw.Draw(canvas)
draw.text((48,28),'Different requests, nearly identical scored stereoisomers',font=ft(55),fill='#152934')
draw.text((48,100),'PORCN  |  CHEMBL3633801 (S) vs CHEMBL3633803 (R)  |  matched seed 1000',font=ft(31),fill='#52616a')
headings=['A   Checkpoint 2: exported structure','B   Checkpoint 3: affinity-head input','C   One request, two structural stages']
images=['01_checkpoint2','02_checkpoint3','03_stage_change']
footers=[['Both requests yield S at Checkpoint 2','Ligand RMSD: 0.014 Å (42 pocket Cα)','Teal: requested S  ·  Pink: requested R'],
         ['Both requests yield R at Checkpoint 3','Ligand RMSD: 0.010 Å (34 pocket Cα)','Teal: requested S  ·  Pink: requested R'],
         ['CHEMBL3633801 changes S to R','Stage-to-stage ligand RMSD: 9.27 Å','Gold: Checkpoint 2  ·  Teal: Checkpoint 3']]
for i in range(3):
    x=i*1000
    draw.text((x+35,175),headings[i],font=ft(33),fill='#152934')
    canvas.paste(Image.open(OUT/f'{images[i]}.png').convert('RGB'),(x,225))
    for j,line in enumerate(footers[i]):draw.text((x+35,1085+j*47),line,font=ft(31),fill='#334854')
    if i:draw.line((x,175,x,1230),fill='#d7dfe3',width=2)
canvas.save(OUT/'structural_case_figure.png',dpi=(300,300))
canvas.save(OUT/'structural_case_figure.pdf',resolution=300)
print('Saved PyMOL session, four scenes, PNG and PDF figure.')
cmd.quit()
