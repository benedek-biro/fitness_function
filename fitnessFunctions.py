from math import fsum, sqrt, log
from copy import copy
from traceHandler import sizeError
import efel
import numpy as np
import modelHandler
import time
import random
import threading
import matplotlib.pyplot as plt
import threading
import json
import collections
import traceback
try:
    import copyreg
except:
    import copyreg

from types import MethodType
import os
import pkg_resources

"""try:
    import cPickle as pickle
except ImportError:
    import pickle

def _pickle_method(method):
    func_name = method.__func__.__name__
    obj = method.__self__
    cls = method.__self__.__class__
    return _unpickle_method, (func_name, obj, cls)

def _unpickle_method(func_name, obj, cls):
    for cls in cls.mro():
        try:
            func = cls.__dict__[func_name]
        except KeyError:
            pass
        else:
            break
    return func.__get__(obj, cls)

try:
	copyreg.pickle(MethodType, _pickle_method, _unpickle_method)
except:
	copyreg.pickle(MethodType, _pickle_method, _unpickle_method)
"""
def frange(start, stop, step):
        """
        Generates range of real values.

        :param start: beginning of range
        :param stop: end of range
        :param step: step size between values

        """
        r = start
        while r < stop:
            yield r
            r += step


class spike_frame():
    """
    Object to represent the important parts of a spike. The parameters stored are the following:

    :param start_pos: the index of the starting position
    :param start_val: the starting value of the spike
    :param peak: the index of the peak value of the spike
    :param peak_val: the peak value of the spike
    :param stop_pos: the index of the end of the spike
    :param stop_val: the value of the end of the spike

    """
    def __init__(self, start, start_val, peak, peak_val, stop, stop_val):
        self.start_pos = start
        self.start_val = start_val
        self.peak = peak
        self.peak_val = peak_val
        self.stop_pos = stop
        self.stop_val = stop_val

class spike(spike_frame):
    """
    The extension of the ``spike_frame`` class as it contains every point in the spike in addition to the
    crucial ones.
    """
    def __init(self, start, start_val, peak, peak_val, stop, stop_val, spike):
        spike_frame.__init__(self, start, start_val, peak, peak_val, stop, stop_val)
        self.s = spike#vector, with the spike in it

class fF_Factory:
    @classmethod
    def create(cls, reader_object, option_object):
        if option_object.type[-1] == "hippounit":
            return fF_HippoUnit(reader_object, option_object)
        else:
            return fF(reader_object, option_object)

class fF(object):
    """
    Class encapsulating the implemented error functions.

    :param reader_object: a ``traceReader`` object containing the input trace(s)
    :param model_object: either ``modelHandlerNeuron`` or ``externalHandler`` object, this performs the model related tasks
    :param option_object: an ``optionHandler`` object with the stored settings

    Main attributes:
        :attr: thres: the spike detection threshold
        :attr: calc_dict: contains references to the existing fitness functions, using its names as keys
        :attr: user_fun_name: the name of the function defined by the user (optional)

    """
    def __init__(self, reader_object, option_object):
        self.fitnes = []
        self.model_trace = []
        self.thres = option_object.spike_thres
        self.model = None
        self.option = option_object
        self.reader = reader_object
        self.calc_dict = {"MSE": self.calc_ase,
                        "MSE (excl. spikes)": self.calc_spike_ase,
                        "Spike count": self.calc_spike,
                        "Spike count (stim.)": self.spike_rate,
                        "ISI differences": self.isi_differ,
                        "Latency to 1st spike": self.first_spike,
                        "AP amplitude": self.AP_overshoot,
                        "AHP depth": self.AHP_depth,
                        "AP width": self.AP_width,
                        "Derivative difference" : self.calc_grad_dif,
                "Windowed MSE": self.calc_windowed_fitness}
        
        



    def setParameters(self, section, params):
        """
        Sets the specified parameters to the given values. If there is a function defined by the user
        it calls that instead.

        :param section: ``list`` of strings specifying precisely
            ("section","channel","channel parameter" or "section" "morphological parameter") the parameter to be set
        :param params: ``list`` of real values to be assigned to the parameters

        .. note::
            The parameters and the values must be in appropriate order and the user must guarantee that
            the parameters are in their valid ranges.

        """
        if self.option.GetUFunString() == "":
            for sec in section:
                if len(str.split(sec, " ")) == 4:
                    self.model.SetChannelParameters(str.strip(str.split(sec, " ")[0]), str.strip(str.split(sec, " ")[1]), str.strip(str.split(sec, " ")[2]), str.strip(str.split(sec, " ")[3]),
                                                    params[section.index(sec)])

                else:
                    self.model.SetMorphParameters(str.strip(str.split(sec, " ")[0]), str.strip(str.split(sec, " ")[1]), params[section.index(sec)])
        else:
            #cal the user def.ed function
            usr_fun(self, params)




    def modelRunner(self, candidates, act_trace_idx):
        """
        Prepares the model for the simulation, runs the simulation and records the appropriate variable.
        If an external simulator is used then it writes the parameters to a file, called "params.param"
        executes command stored in the ``model`` member and tries to read the model's output from a file,
        called "trace.dat".

        :param candidates: the new parameter set generated by the optimization algorithm as a ``list`` of real values
        :param act_trace_idx: used by the external simulator to select current stimulation protocol

        """

    
        error=0
        from modelHandler import externalHandler
        if isinstance(self.model, externalHandler):
            param_sum=sum(candidates)
            pid = str(os.getpid())
            current_time = str(time.time() + param_sum).replace('.','')
            unique_ID = pid #+ current_time		# commented out by Gabor
            self.model.record[0] = []
            print('PID ', pid, ' ************')
            
            with open(self.option.base_dir + "/params" + unique_ID + ".param" , "w+") as out_handler:
                for c in candidates:
                    out_handler.write(str(c) + "\n")
                out_handler.write(str(act_trace_idx))

            #os.chdir(self.option.base_dir)		# commented out by Gabor

            from subprocess import call
            error=call(self.model.GetExec(unique_ID, self.option.base_dir))	# self.option.base_dir is added by Gabor (base_dir in modelHandler.py)
            
            params_file = 'params' + unique_ID + '.param' 
            os.chdir(self.option.base_dir)
            try:
                if(params_file != 'params.param'):
                    os.remove(params_file)
            except OSError:
                pass
            

            try:
                with open(self.option.base_dir + '/trace' + unique_ID + '.dat', "r") as in_handler:
                    for line in in_handler:
                        self.model.record[0].append(float(line.split()[-1]))
            except OSError as e:
                print(e)
                return 1

             
            try:
                with open(self.option.base_dir + '/spike' + unique_ID + '.dat', "r") as in_handler:
                    self.model.spike_times = []
                    for line in in_handler:
                        self.model.spike_times.append(int(float(line) / (1000.0 / self.option.input_freq)))
                        #print self.model.spike_times[1:10]
            except OSError:
                pass
            
            
            try:
            	os.remove(self.option.base_dir + '/trace' + unique_ID + '.dat')
            except OSError:
                pass


            try:
                os.remove(self.option.base_dir + '/spike' + unique_ID + '.dat')
            except OSError:
                pass
            
            

        else:
            settings = self.option.GetModelRun()#1. is the integrating step dt
            if self.option.type[-1]!= 'features':
                settings.append(self.reader.data.step)
            else:
                settings.append(0.05)
            
            
            self.model.RunControll(settings)

        return error

    def ReNormalize(self, l):
        """
        Performs a re-normalization (from [0,1] to real parameter space) based on the parameter
        bounds specified in the ``option`` object.
        Uses logarithmic or linear mapping depending on ``option.normalization_type``.

        :param l: a ``list`` of normalized values in [0,1]

        :return: the re-normalized values in a ``list``

        """
        norm_type = getattr(self.option, 'normalization_type', 'logarithmic')
        tmp = []
        for i in range(len(l)):
            lo = self.option.boundaries[0][i]
            hi = self.option.boundaries[1][i]
            if norm_type == 'logarithmic':
                import math
                tmp.append(math.exp(l[i] * (math.log(hi) - math.log(lo)) + math.log(lo)))
            else:
                tmp.append(l[i] * (hi - lo) + lo)
        return tmp

    def normalize(self, values):
        """
        Normalizes the values of the given ``list`` to [0,1] using the defined boundaries.
        Uses logarithmic or linear mapping depending on ``option.normalization_type``.

        :param values: the ``list`` of values in real parameter space

        :return: the ``list`` of normalized values in [0,1]

        """
        norm_type = getattr(self.option, 'normalization_type', 'logarithmic')
        tmp = []
        for i in range(len(values)):
            lo = self.option.boundaries[0][i]
            hi = self.option.boundaries[1][i]
            if norm_type == 'logarithmic':
                import math
                tmp.append((math.log(values[i]) - math.log(lo)) / (math.log(hi) - math.log(lo)))
            else:
                tmp.append((values[i] - lo) / (hi - lo))
        return tmp


    # spike detection
    def detectSpike(self, vect):
        """
        Detects spikes in the input using the spike detection threshold ``thres`` and generates ``spike_frames``.
        A spike is detected when the input value exceeds the threshold, after some increase, reaches a maximum,
        then drops under the threshold. These events (crossing the threshold while rising, maximum, crossing the threshold while droping)
        are used in the creation of the ``spike_frame`` instance which will represent the detected spike.

        :param vect: the trace as ``list`` of real values

        :return: a ``list`` of ``spike_frame`` instances

        """
        start_pos = 0
        stop_pos = 0
        start = 0
        temp1 = []
        for n in range(len(vect)):
            if vect[n] > self.thres and start == 0:
                start_pos = n
                start = 1
            elif vect[n] < self.thres and start == 1:
                stop_pos = n
                start = 0
                s = spike_frame(start_pos, vect[start_pos], start_pos+vect[start_pos:stop_pos].index(max(vect[start_pos:stop_pos])), max(vect[start_pos:stop_pos]), stop_pos, vect[stop_pos])
                temp1.append(s)
        return temp1


        #calculates the gradient at the given time
    def calc_grad_dif(self, mod_t, exp_t, args):
        """
        Calculates the normalized average squared differences of derivatives of the given traces.
        The gradient is calculated as follows:
        ::

            grad_a=((mod_t[i+1]-mod_t[i-1])/(2*dt))

        where dt is the step between to points in the trace

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        :return: the normalized average squared differences of derivatives where the normalization is done
            by the squared range of the input trace
        """
        dt = self.reader.data.step
        grad_a = 0
        grad_b = 0
        grad_b_list=[]
        tmp = []
        for i in range(1, min(len(mod_t), len(exp_t)) - 1):
            grad_a = ((mod_t[i + 1] - mod_t[i - 1]) / (2 * dt))
            grad_b = ((exp_t[i + 1] - exp_t[i - 1]) / (2 * dt))
            tmp.append((grad_a - grad_b) ** 2)
            grad_b_list.append(grad_b)
        try:
            if self.option.output_level == "1":
                print("grad dif")
                print(fsum(tmp) / len(tmp) / (pow(max(grad_b_list) - min(grad_b_list), 2)))
        except OverflowError:
                return 1

        return fsum(tmp) / len(tmp) / (pow(max(grad_b_list) - min(grad_b_list), 2))


        #compares the number of spikes in the traces
        #counting only traces which are during the stimulus
    def spike_rate(self, mod_t, exp_t, args):
        """
        Calculates the normalized absolute difference in number of spikes that occur during the time of the stimulus.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        :return: the normalized absolute difference in spike numbers

        """
        temp_fit = 0
        window = int(self.option.spike_window)
        stim_dur = self.option.stim_dur
        if stim_dur >= 1e9 or stim_dur==0:
            stim_dur = self.option.input_length
        add_data = args.get("add_data", None)
        spikes = [[], []]
        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t[int(self.option.stim_del * self.option.input_freq / 1000):int(self.option.stim_del * self.option.input_freq / 1000 + stim_dur * self.option.input_freq / 1000)])
        elif len(self.model.spike_times)!=0:
            #print "using spike times"
            for sp_t in self.model.spike_times:
                start_pos=sp_t-window
                if start_pos<0:
                    start_pos=0
                start_val=mod_t[start_pos]
                peak_pos=sp_t
                peak_val=mod_t[sp_t]
                end_pos=sp_t+window
                if end_pos>=len(mod_t):
                    end_pos=len(mod_t)-1
                end_val=mod_t[end_pos]

                spikes[0].append(spike_frame(start_pos,start_val,peak_pos,peak_val,end_pos,end_val))

        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t[int(self.option.stim_del * self.option.input_freq / 1000):int(self.option.stim_del * self.option.input_freq / 1000 + stim_dur * self.option.input_freq / 1000)])
        mod_spike = len(spikes[0])
        exp_spike = len(spikes[1])
        temp_fit += float(abs(mod_spike - exp_spike)) / float(exp_spike + mod_spike + 1)
        if self.option.output_level == "1":
            print("spike rate:")
            print("mod: ", len(spikes[0]))
            print("exp: ", len(spikes[1]))
            print(temp_fit)
        return temp_fit


        #compares the two traces based on the
        #differences in the interspike intervals (isi)
        #normalized
        #returns 2 if model trace has no spikes
        #The value of k was either
        #four ISIs or one-fifth of the total number of ISIs, whichever was the smaller
        #of the two
    def isi_differ(self, mod_t, exp_t, args):
        """
        Calculates the normalized average absolute ISI difference in the two traces.
        The first half of the spikes or the first four spikes (whichever is less) are excluded from the calculation.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        .. note::
            If neither trace contains spikes, the function returns zero.
            If one traces has no spikes, but the other has the function returns one.

        :return: the normalized average absolute ISI difference

        """
        add_data = args.get("add_data", None)
        window = int(self.option.spike_window)
        spikes = [[], []]
        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t)
        elif len(self.model.spike_times)!=0:
            #print "using spike times"
            for sp_t in self.model.spike_times:
                start_pos=sp_t-window
                if start_pos<0:
                    start_pos=0
                start_val=mod_t[start_pos]
                peak_pos=sp_t
                peak_val=mod_t[sp_t]
                end_pos=sp_t+window
                if end_pos>=len(mod_t):
                    end_pos=len(mod_t)-1
                end_val=mod_t[end_pos]

                spikes[0].append(spike_frame(start_pos,start_val,peak_pos,peak_val,end_pos,end_val))
        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)
        tmp = []
        #tmp.append(abs(len(spikes[0])-len(spikes[1]))/max( float(len(spikes[0])),float(len(spikes[1])-1) ))
        if (len(spikes[0]) < 2) and (len(spikes[1]) < 2):
            return 0
        if (len(spikes[0]) < 2) != (len(spikes[1]) < 2):
            return 1
        for s in range(min(len(spikes[0]), len(spikes[1])) - 1):
            tmp.append(abs((spikes[0][s + 1].peak - spikes[0][s].peak)
                        - (spikes[1][s + 1].peak - spikes[1][s].peak)))
        if len(spikes[0]) > len(spikes[1]):
            tmp.append((spikes[0][-1].peak - spikes[0][len(spikes[1])-1].peak))
        elif len(spikes[0]) < len(spikes[1]):
            tmp.append((spikes[1][-1].peak - spikes[1][len(spikes[0])-1].peak))

        if self.option.output_level == "1":
            print("isi difference:")
            print("mod: ", len(spikes[0]))
            print("exp: ", len(spikes[1]))
            print(fsum(tmp), " / ", len(exp_t), " = ", fsum(tmp) / len(exp_t))
        return fsum(tmp) / len(exp_t)


        #compares the two traces based on the latency of the first spikes
    def first_spike(self, mod_t, exp_t, args):
        """
        Calculates the normalized squared latency differences of the first spikes.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        .. note::
            If neither trace contains spikes, the function returns zero.
            If one traces has no spikes, but the other has the function returns one.

        :return: the normalized squared latency differences of the first spikes,
            where the normalization is done by the length of the length of ``exp_t``

        """
        add_data = args.get("add_data", None)
        spikes = [[], []]
        window = int(self.option.spike_window)
        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t)
        elif len(self.model.spike_times)!=0:
            #print "using spike times"
            for sp_t in self.model.spike_times:
                start_pos=sp_t-window
                if start_pos<0:
                    start_pos=0
                start_val=mod_t[start_pos]
                peak_pos=sp_t
                peak_val=mod_t[sp_t]
                end_pos=sp_t+window
                if end_pos>=len(mod_t):
                    end_pos=len(mod_t)-1
                end_val=mod_t[end_pos]

                spikes[0].append(spike_frame(start_pos,start_val,peak_pos,peak_val,end_pos,end_val))
        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)

        if (len(spikes[0]) < 1) and (len(spikes[1]) < 1):
            return 0
        if (len(spikes[0]) < 1) != (len(spikes[1]) < 1):
            return 1
        try:
            if self.option.output_level == "1":
                print("first spike")
                print("mod: ", len(spikes[0]))
                print("exp: ", len(spikes[1]))
                print(float(pow(spikes[0][0].start_pos - spikes[1][0].start_pos, 2)) / (len(exp_t)**2))
        except OverflowError:
            print("overflow")
            return 1
        return float(pow(spikes[0][0].start_pos - spikes[1][0].start_pos, 2)) / (len(exp_t)**2)


        #compares the traces based on the spike heights (heights calculated as the following:
        #abs(peak avlue-spike threshold) )
        #normalized
    def AP_overshoot(self, mod_t, exp_t, args):
        """
        Calculates the normalized average squared differences of AP overshoots. Overshoots are defined
        as the difference of the peak value from the threshold.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        .. note::
            Only the first k common spikes are compared, and there is no penalty for one trace
            having more spike than the other.

        .. note::
            If neither trace contains spikes, the function returns zero.
            If one traces has no spikes, but the other has the function returns one.

        :return: the normalized average squared differences of AP overshoots where the normalization is
            done by the maximal peak value in the input trace

        """
        add_data = args.get("add_data", None)
        spikes = [[], []]
        window = int(self.option.spike_window)
        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t)
        elif len(self.model.spike_times)!=0:
            #print "using spike times"
            for sp_t in self.model.spike_times:
                start_pos=sp_t-window
                if start_pos<0:
                    start_pos=0
                start_val=mod_t[start_pos]
                peak_pos=sp_t
                peak_val=mod_t[sp_t]
                end_pos=sp_t+window
                if end_pos>=len(mod_t):
                    end_pos=len(mod_t)-1
                end_val=mod_t[end_pos]

                spikes[0].append(spike_frame(start_pos,start_val,peak_pos,peak_val,end_pos,end_val))

        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)
        if (len(spikes[0]) < 1) and (len(spikes[1]) < 1):
            return 0
        if ((len(spikes[0]) < 1) != (len(spikes[1]) < 1)):
            return 1
        max_amp = max([x.peak_val - self.thres for x in spikes[1]])
        if max_amp == 0:
            max_amp = 1e-12
        tmp = [pow((s1.peak_val - self.thres) - (s2.peak_val - self.thres), 2) for s1, s2 in zip(spikes[0], spikes[1])]
        try:
            if self.option.output_level == "1":
                print("AP oveshoot:")
                print("mod: ", len(spikes[0]))
                print("exp: ", len(spikes[1]))
                print(fsum(tmp) / len(tmp) / (max_amp**2))
            return  fsum(tmp) / len(tmp) / (max_amp**2)
        except OverflowError:
            print("overflow")
            return 1


        #compares the two traces based on the after-hyperpolarization depth
        #basically finds the minimum value between spikes and compares them
        #normalized
        #calculate average value of the minimum voltage between two APs for both traces,
        #take absolute (or squared) difference,
        #normalize by (square of) the range of all exp voltage values
        #(subthreshold range would be even better, but may be more difficult).
    def AHP_depth(self, mod_t, exp_t, args):
        """
        Calculates the normalized squared average of the differences in after-hyperpolarization depth.
        The AHP-depth is defined as the minimum value between two spikes.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        .. note::
            If neither trace contains spikes, the function returns zero.
            If one traces has no spikes, but the other has the function returns one.

        :return: the normalized squared average of the differences in after-hyperpolarization depth,
            where the normalization is done by the squared sub-threshold range of the input trace

        """
        add_data = args.get("add_data", None)
        spikes = [[], []]
        window = int(self.option.spike_window)
        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t)
        elif len(self.model.spike_times)!=0:
            #print "using spike times"
            for sp_t in self.model.spike_times:
                start_pos=sp_t-window
                if start_pos<0:
                    start_pos=0
                start_val=mod_t[start_pos]
                peak_pos=sp_t
                peak_val=mod_t[sp_t]
                end_pos=sp_t+window
                if end_pos>=len(mod_t):
                    end_pos=len(mod_t)-1
                end_val=mod_t[end_pos]

                spikes[0].append(spike_frame(start_pos,start_val,peak_pos,peak_val,end_pos,end_val))

        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)
        if (len(spikes[0]) < 1) and (len(spikes[1]) < 1):
            return 0
        if (len(spikes[0]) < 1) != (len(spikes[1]) < 1):
            return 1
        e = []
        m = []
        for s1, s2 in zip(list(range(len(spikes[0]))), list(range(len(spikes[1])))):
            try:
                m.append(min(mod_t[spikes[0][s1].stop_pos:spikes[0][s2 + 1].start_pos]))
                e.append(min(exp_t[spikes[1][s2].stop_pos:spikes[1][s2 + 1].start_pos]))
            except IndexError:
                m.append(min(mod_t[spikes[0][s1].stop_pos:]))
                e.append(min(exp_t[spikes[1][s2].stop_pos:]))

        avg_e = fsum(e) / len(e)
        avg_m = fsum(m) / len(m)
        sub_t_e = [x for x in exp_t if x < self.thres]
        try:
            if self.option.output_level == "1":
                print("AHP depth:")
                print("mod: ", len(spikes[0]))
                print("exp: ", len(spikes[1]))
                print(pow(avg_e - avg_m, 2) / pow(max(sub_t_e) - min(sub_t_e), 2))
        except OverflowError:
                return 1
        tmp = pow(avg_e - avg_m, 2) / pow(max(sub_t_e) - min(sub_t_e), 2)
        return tmp


        #compares the traces based on the width of the action potentials
        #the width is computed at the base of the spike and at the middle of the spike
        #not normalized
    def AP_width(self, mod_t, exp_t, args):
        """
        Calculates the normalized squared average differences of the width of APs.
        The width is defined as follows:
        ::

            (s1.stop_pos-s1.start_pos)/2

        where s1 is a spike instance

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        .. note::
            If neither trace contains spikes, the function returns zero.
            If one traces has no spikes, but the other has the function returns one.

        :return: the normalized squared average differences of the width of APs, where the normalization
            is done by the average spike width of the input trace

        """
        add_data = args.get("add_data", None)
        spikes = [[], []]
        spikes[0] = self.detectSpike(mod_t)
        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)
        if (len(spikes[0]) < 1) and (len(spikes[1]) < 1):
            return 0
        if (len(spikes[0]) < 1) != (len(spikes[1]) < 1):
            return 1
        avg1 = []
        avg2 = []
        for s1, s2 in zip(spikes[0], spikes[1]):
            avg1.append((s1.stop_pos - s1.start_pos) / 2)
            avg2.append((s2.stop_pos - s2.start_pos) / 2)


        try:
            if self.option.output_level == "1":
                print("mod: ", len(spikes[0]))
                print("exp: ", len(spikes[1]))
                print("AP width:")
                print(pow((fsum(avg2) / len(avg2) - fsum(avg1) / len(avg1)) / (fsum(avg2) / len(avg2)), 2))
        except OverflowError:
            print("overflow")
            return 1
        return pow((fsum(avg2) / len(avg2) - fsum(avg1) / len(avg1)) / (fsum(avg2) / len(avg2)), 2)


        #calculates the averaged squared error's of the close proximity of spikes
    def calc_spike_ase(self, mod_t, exp_t, args):
        """
        Calculates the normalized average squared differences of the sub-threshold segments of the traces.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        :return: the normalized average squared differences (for details, see calc_ase)

        """
        add_data = args.get("add_data", None)
        #tmp=[]
        spikes = [[], []]
        window = int(self.option.spike_window)
        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t)
        elif len(self.model.spike_times)!=0:
            #print "using spike times"
            for sp_t in self.model.spike_times:
                start_pos=sp_t-window
                if start_pos<0:
                    start_pos=0
                start_val=mod_t[start_pos]
                peak_pos=sp_t
                peak_val=mod_t[sp_t]
                end_pos=sp_t+window
                if end_pos>=len(mod_t):
                    end_pos=len(mod_t)-1
                end_val=mod_t[end_pos]

                spikes[0].append(spike_frame(start_pos,start_val,peak_pos,peak_val,end_pos,end_val))

        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)
        e = copy(mod_t)
        m = copy(exp_t)
        if (len(spikes[1]) < 1) and (len(spikes[0]) < 1):
            return self.calc_ase(mod_t, exp_t, args)
        for s_e in spikes[1]:
            e[int(s_e.start_pos - window):int(s_e.stop_pos + window)] = [0] * (int(s_e.stop_pos + window) - int(s_e.start_pos - window))
            m[int(s_e.start_pos - window):int(s_e.stop_pos + window)] = [0] * (int(s_e.stop_pos + window) - int(s_e.start_pos - window))

        for s_m in spikes[0]:
            m[int(s_m.start_pos - window):int(s_m.stop_pos + window)] = [0] * (int(s_m.stop_pos + window) - int(s_m.start_pos - window))
            e[int(s_m.start_pos - window):int(s_m.stop_pos + window)] = [0] * (int(s_m.stop_pos + window) - int(s_m.start_pos - window))
#        tmp.append(self.calc_ase(a[0:spikes[1][0].start_pos-window],
#                                 b[0:spikes[1][0].start_pos-window],args))
#        for i,s in enumerate(spikes[1]):
#            try:
#                tmp.append(self.calc_ase(a[s.stop_pos+window:spikes[1][i+1].start_pos-window],
#                                         b[s.stop_pos+window:spikes[1][i+1].start_pos-window],args ))
#            except IndexError:
#                tmp.append(self.calc_ase(a[spikes[1][i].stop_pos+window:],b[spikes[1][i].stop_pos+window:],args ))
#        print fsum(tmp)/len(tmp)
        if self.option.output_level == "1":
            print("spike_ase")
            print("mod: ", len(spikes[0]))
            print("exp: ", len(spikes[1]))
            print(self.calc_ase(m, e, args))
        return self.calc_ase(m, e, args)

    def calc_ase(self, mod_t, exp_t, args):
        """
        Calculates the normalized average squared difference of the traces.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        :return: the normalized average squared difference, where the normalization is done by
            the squared range of the input trace

        """
        temp = []
        for n in range(min([len(exp_t), len(mod_t)])):
            try:
                temp.append(pow(exp_t[n] - mod_t[n], 2))
            except OverflowError:
                return 1
            #except TypeError:
            #    return 1
        try:
            if self.option.output_level == "1":
                print("ase")
                print(fsum(temp) / len(temp) / (pow(max(exp_t) - min(exp_t), 2)))
        except OverflowError:
                return 1
        
        if min(exp_t) == max(exp_t):      # if the max and min of the exp data is equal, there is no need for normalization in the calculation of ase
            return fsum(temp) / len(temp) #/ (pow(max(exp_t) - min(exp_t), 2))
        else:    
            return fsum(temp) / len(temp) / (pow(max(exp_t) - min(exp_t), 2))


    def calc_windowed_fitness(self, mod_t, exp_t, args):
        """
        Weighted windowed MSE objective with configurable number of windows.

        Configuration supports two formats:

        1) New format (preferred): ``option.windowed_fitness`` is a list of window objects:
           [
             {"end_ms": 90000.0, "weight": 4.0, "norm_range": 0.5495},
             {"end_ms": 210000.0, "weight": 4.0},
             {"end_ms": -1, "weight": 2.0}
           ]

           Windows are continuous by definition:
           - first window starts at 0 ms
           - each next window starts right after previous end
           - ``end_ms = -1`` means until end of trace

           ``end_ms`` accepts absolute timestamps (preferred). If a value is
           below the inferred input start timestamp, it is interpreted as
           relative time for backward compatibility.

        2) Legacy dict format (kept for compatibility):
           uses dip/recovery/late windows and optional legacy weights.

        For each window, the contribution is:
            weight * MSE(window) / (norm_range^2)

        If ``norm_range`` is omitted for a window, full-trace experimental range is used.
        """
        cfg = getattr(self.option, "windowed_fitness", {}) or {}

        step_ms = float(getattr(self.option, "run_controll_dt", 1.0) or 1.0)
        if isinstance(cfg, dict):
            step_ms = float(cfg.get("time_step_ms", step_ms) or step_ms)

        def infer_input_start_ms(default_start=0.0):
            """
            Returns first timestamp from input trace file when available.
            Falls back to 0.0 if it cannot be inferred.
            """
            try:
                input_path = getattr(self.option, "input_dir", None)
                if not input_path:
                    return float(default_start)
                with open(input_path, "r") as infile:
                    for line in infile:
                        stripped = line.strip()
                        if not stripped:
                            continue
                        parts = stripped.split()
                        if len(parts) < 2:
                            continue
                        # time-value format: first column is timestamp
                        return float(parts[0])
            except Exception:
                pass
            return float(default_start)

        input_start_ms = infer_input_start_ms(0.0)

        def to_index(ms):
            if step_ms <= 0:
                return 0
            ms_val = float(ms)
            # Preferred mode: absolute timestamps from input file.
            # Backward-compatible mode: small values are treated as relative.
            if ms_val >= input_start_ms:
                rel_ms = ms_val - input_start_ms
            else:
                rel_ms = ms_val
            return int(round(rel_ms / step_ms))

        # IMPORTANT: run.py appends one extra row to the model trace containing the
        # pre-LTD Ca value (cas * 1e6 / 100, in nM/100 units). That row must NEVER be
        # included in the conductance MSE loop. Cap the loop strictly at len(exp_t).
        n = min(len(mod_t) - 1, len(exp_t))
        if n < 1:
            n = min(len(mod_t), len(exp_t))
        if n < 1:
            return 1

        # Full-trace range is the safest default for MSE normalization.
        full_range = max(exp_t) - min(exp_t)
        if full_range == 0:
            full_range = 1.0

        def mse_window(start, end, norm_range):
            vals = []
            for i in range(start, end + 1):
                vals.append((exp_t[i] - mod_t[i]) ** 2)
            if not vals:
                return 0.0
            norm = float(norm_range) if norm_range is not None else full_range
            if norm == 0:
                norm = 1.0
            return (fsum(vals) / len(vals)) / (norm ** 2)

        def time_at(idx):
            """Absolute timestamp (ms) at sample index ``idx``."""
            return input_start_ms + idx * step_ms

        def smooth_segment(start, end, k=3):
            """Return centred moving-average smoothed copy of mod_t[start:end+1].

            k must be odd. Reduces single-sample noise before argmax/argmin
            so that digitisation noise in either trace cannot drag a feature
            to a spurious neighbouring sample. For window slices shorter
            than k, returns the unsmoothed slice.
            """
            seg = mod_t[start:end + 1]
            n_seg = len(seg)
            if n_seg < k:
                return list(seg)
            half = k // 2
            out = list(seg)
            for i in range(half, n_seg - half):
                acc = 0.0
                for j in range(i - half, i + half + 1):
                    acc += seg[j]
                out[i] = acc / k
            return out

        def _huber_pen(observed, target, tol, weight):
            """Huber-style penalty: quadratic inside |Δ|<=tol, linear beyond.

            Provides a moderate, non-vanishing gradient when observed is far
            from target so the optimizer can find the basin from any starting
            point, while preserving a quadratic well near the target so fine
            tuning still works.
            """
            if tol == 0 or weight == 0:
                return 0.0
            d = abs(observed - target) / tol
            if d <= 1.0:
                return weight * d * d
            return weight * (2.0 * d - 1.0)

        def eval_window_features(start, end, feat_cfg):
            """Evaluate optional feature penalties on window [start, end].

            feat_cfg is a dict with optional keys:
                ``max_value``: {target, tol, weight}                 -- Huber
                ``max_time``:  {target, tol_ms, weight}              -- Huber
                ``min_value``: {target, tol, weight}                 -- Huber
                ``min_time``:  {target, tol_ms, weight}              -- Huber
                ``min_span``:  {target, tol, weight}                 -- one-sided
                    Penalises traces whose (max-min) inside this window is
                    smaller than ``target``. Quadratic in (target-observed)/tol
                    when observed < target, zero otherwise. Use this to break
                    flat-line basins that satisfy max/min individually by
                    sitting at the midpoint.
                ``max_span``:  {target, tol, weight}                 -- one-sided
                    Penalises traces whose (max-min) inside this window is
                    larger than ``target``. Quadratic in (observed-target)/tol
                    when observed > target, zero otherwise. Use this to cap
                    runaway oscillations that satisfy ``min_span`` by swinging
                    far above the experimental amplitude.
                ``descent_required``: {slack, tol, weight}            -- one-sided
                    Penalises traces whose averaged last samples sit higher
                    than the averaged first samples by more than ``slack``.
                    Forces the gross direction of the window to be downward.
                ``ascent_required``:  {slack, tol, weight}            -- one-sided
                    Symmetric to ``descent_required`` but for upward direction.
                ``trend_target``:    {target, tol, weight}            -- two-sided
                    Two-sided directional constraint. Computes
                    ``drift = avg(last edge) - avg(first edge)`` and applies
                    a Huber penalty against the signed ``target``. Punishes
                    flat lines and wrong-direction lines symmetrically; the
                    target encodes the expected end-to-end change of the
                    smoothed trace inside the window (negative = descent,
                    positive = ascent). Use this as a stronger replacement
                    for ``descent_required``/``ascent_required`` when a
                    flat-line basin must be excluded.
                ``dip_below_endpoints``: {target, tol, weight}        -- one-sided
                    Topology / non-monotonicity reward. Computes
                    ``dip = min(endpoint values) - min(trace)``; this is
                    exactly zero for any monotonic trace (rising OR
                    descending) regardless of curvature, and equals the
                    interior-trough depth below the lower endpoint for
                    V-shapes. ``target`` is the desired interior dip depth.
                    A quadratic deficit penalty fires whenever observed
                    ``dip`` < ``target``. Use this on a window spanning
                    "before the dip" through "recovery" to ensure the
                    optimizer cannot satisfy other constraints with a
                    monotonic trace.
                ``peak_above_endpoints``: {target, tol, weight}       -- one-sided
                    Symmetric to ``dip_below_endpoints`` for upward bumps:
                    ``peak = max(trace) - max(endpoint values)``, zero for
                    any monotonic trace, positive when an interior maximum
                    rises above both endpoints.
                ``dip_existence``: {tol, weight}                      -- saturating
                    Harsh discriminator that rewards the EXISTENCE of any
                    interior trough below the endpoints, regardless of
                    depth. Computes ``dip = min(endpoints) - min(trace)``
                    (clamped at 0) and applies
                    ``penalty = weight * tol^2 / (tol^2 + dip^2)``.
                    At dip=0 (monotonic) the full weight is paid; at
                    dip=tol penalty halves; at dip=3*tol it is ~weight/10.
                    Use this with a small ``tol`` (e.g. 0.005) to create a
                    steep gradient out of the flat / monotonic basin so
                    the optimizer cannot stay on monotonic shapes when any
                    nearby dip exists.
                ``peak_existence``: {tol, weight}                     -- saturating
                    Symmetric to ``dip_existence`` for upward bumps.

            Missing keys silently skipped. Returns the summed penalty.
            """
            if not isinstance(feat_cfg, dict) or end < start:
                return 0.0
            seg_smooth = smooth_segment(start, end, k=3)
            if not seg_smooth:
                return 0.0
            local_max_idx = 0
            local_min_idx = 0
            for i in range(1, len(seg_smooth)):
                if seg_smooth[i] > seg_smooth[local_max_idx]:
                    local_max_idx = i
                if seg_smooth[i] < seg_smooth[local_min_idx]:
                    local_min_idx = i
            max_val = seg_smooth[local_max_idx]
            min_val = seg_smooth[local_min_idx]
            max_time = time_at(start + local_max_idx)
            min_time = time_at(start + local_min_idx)

            penalty = 0.0
            specs = (
                ("max_value", max_val, "tol"),
                ("min_value", min_val, "tol"),
                ("max_time",  max_time, "tol_ms"),
                ("min_time",  min_time, "tol_ms"),
            )
            for key, observed, tol_key in specs:
                spec = feat_cfg.get(key)
                if not isinstance(spec, dict):
                    continue
                try:
                    target = float(spec.get("target"))
                    tol = float(spec.get(tol_key))
                    f_w = float(spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    continue
                penalty += _huber_pen(observed, target, tol, f_w)

            # One-sided span penalty: (max - min) must be at least target.
            span_spec = feat_cfg.get("min_span")
            if isinstance(span_spec, dict):
                try:
                    span_target = float(span_spec.get("target"))
                    span_tol = float(span_spec.get("tol"))
                    span_w = float(span_spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    span_target = span_tol = span_w = 0.0
                if span_tol != 0 and span_w != 0:
                    observed_span = max_val - min_val
                    deficit = span_target - observed_span
                    if deficit > 0:
                        penalty += span_w * (deficit / span_tol) ** 2

            # One-sided cap penalty: (max - min) must not exceed target.
            cap_spec = feat_cfg.get("max_span")
            if isinstance(cap_spec, dict):
                try:
                    cap_target = float(cap_spec.get("target"))
                    cap_tol = float(cap_spec.get("tol"))
                    cap_w = float(cap_spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    cap_target = cap_tol = cap_w = 0.0
                if cap_tol != 0 and cap_w != 0:
                    observed_span = max_val - min_val
                    excess = observed_span - cap_target
                    if excess > 0:
                        penalty += cap_w * (excess / cap_tol) ** 2

            # Topology / non-monotonicity rewards. These are exactly zero for
            # any monotonic trace (regardless of slope), so a quadratic
            # deficit penalty discriminates strongly between monotonic shapes
            # and any trace with an interior trough or peak.
            dip_spec = feat_cfg.get("dip_below_endpoints")
            if isinstance(dip_spec, dict):
                try:
                    dip_target = float(dip_spec.get("target"))
                    dip_tol = float(dip_spec.get("tol"))
                    dip_w = float(dip_spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    dip_target = dip_tol = dip_w = 0.0
                if dip_tol != 0 and dip_w != 0 and len(seg_smooth) >= 2:
                    e_min = min(seg_smooth[0], seg_smooth[-1])
                    observed_dip = e_min - min_val  # >= 0; 0 for monotonic
                    if observed_dip < 0:
                        observed_dip = 0.0
                    deficit = dip_target - observed_dip
                    if deficit > 0:
                        penalty += dip_w * (deficit / dip_tol) ** 2

            peak_spec = feat_cfg.get("peak_above_endpoints")
            if isinstance(peak_spec, dict):
                try:
                    peak_target = float(peak_spec.get("target"))
                    peak_tol = float(peak_spec.get("tol"))
                    peak_w = float(peak_spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    peak_target = peak_tol = peak_w = 0.0
                if peak_tol != 0 and peak_w != 0 and len(seg_smooth) >= 2:
                    e_max = max(seg_smooth[0], seg_smooth[-1])
                    observed_peak = max_val - e_max  # >= 0; 0 for monotonic
                    if observed_peak < 0:
                        observed_peak = 0.0
                    deficit = peak_target - observed_peak
                    if deficit > 0:
                        penalty += peak_w * (deficit / peak_tol) ** 2

            # Saturating topology rewards. These are FULL ``weight`` for any
            # monotonic trace and decay smoothly as a soft 1/(1+x^2) curve as
            # an interior trough/peak develops. Used to create a steep
            # gradient out of the flat / monotonic basin even when the dip
            # is shallow.
            dip_ex_spec = feat_cfg.get("dip_existence")
            if isinstance(dip_ex_spec, dict) and len(seg_smooth) >= 2:
                try:
                    dip_ex_tol = float(dip_ex_spec.get("tol"))
                    dip_ex_w = float(dip_ex_spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    dip_ex_tol = dip_ex_w = 0.0
                if dip_ex_tol > 0 and dip_ex_w != 0:
                    e_min = min(seg_smooth[0], seg_smooth[-1])
                    observed_dip = e_min - min_val
                    if observed_dip < 0:
                        observed_dip = 0.0
                    t2 = dip_ex_tol * dip_ex_tol
                    penalty += dip_ex_w * t2 / (t2 + observed_dip * observed_dip)

            peak_ex_spec = feat_cfg.get("peak_existence")
            if isinstance(peak_ex_spec, dict) and len(seg_smooth) >= 2:
                try:
                    peak_ex_tol = float(peak_ex_spec.get("tol"))
                    peak_ex_w = float(peak_ex_spec.get("weight", 0.0))
                except (TypeError, ValueError):
                    peak_ex_tol = peak_ex_w = 0.0
                if peak_ex_tol > 0 and peak_ex_w != 0:
                    e_max = max(seg_smooth[0], seg_smooth[-1])
                    observed_peak = max_val - e_max
                    if observed_peak < 0:
                        observed_peak = 0.0
                    t2 = peak_ex_tol * peak_ex_tol
                    penalty += peak_ex_w * t2 / (t2 + observed_peak * observed_peak)

            # Direction (trend) penalties. Compare averaged endpoints of the
            # smoothed segment to enforce the gross direction of the window.
            # ``descent_required``: trace should descend (last <= first + slack)
            # ``ascent_required``:  trace should ascend  (last >= first - slack)
            # Each spec: {slack, tol, weight}. ``slack`` is the allowed
            # opposite-direction drift before the penalty turns on, ``tol`` is
            # the quadratic scale once it is on, ``weight`` is the multiplier.
            n_seg = len(seg_smooth)
            if n_seg >= 2:
                edge = max(1, min(3, n_seg // 4))
                first_avg = sum(seg_smooth[:edge]) / edge
                last_avg = sum(seg_smooth[-edge:]) / edge
                drift = last_avg - first_avg  # positive => ascending
                for key, sign in (("descent_required", +1), ("ascent_required", -1)):
                    trend_spec = feat_cfg.get(key)
                    if not isinstance(trend_spec, dict):
                        continue
                    try:
                        slack = float(trend_spec.get("slack", 0.0))
                        tol = float(trend_spec.get("tol"))
                        t_w = float(trend_spec.get("weight", 0.0))
                    except (TypeError, ValueError):
                        continue
                    if tol == 0 or t_w == 0:
                        continue
                    excess = sign * drift - slack
                    if excess > 0:
                        penalty += t_w * (excess / tol) ** 2

                # Two-sided trend penalty: drift should equal a signed target.
                # Spec: {target, tol, weight}. Huber on |drift - target|/tol.
                trend_spec = feat_cfg.get("trend_target")
                if isinstance(trend_spec, dict):
                    try:
                        trend_target = float(trend_spec.get("target"))
                        trend_tol = float(trend_spec.get("tol"))
                        trend_w = float(trend_spec.get("weight", 0.0))
                    except (TypeError, ValueError):
                        trend_target = trend_tol = trend_w = 0.0
                    if trend_tol > 0 and trend_w != 0:
                        penalty += _huber_pen(drift, trend_target, trend_tol, trend_w)
            return penalty

        # Normalize config to a list of windows in the new schema.
        windows_cfg = None
        if isinstance(cfg, list):
            windows_cfg = cfg
        elif isinstance(cfg, dict) and isinstance(cfg.get("windows", None), list):
            windows_cfg = cfg.get("windows")
        elif isinstance(cfg, dict):
            # Legacy compatibility path: convert named windows to continuous windows.
            legacy_weights = cfg.get("weights", [4.0, 4.0, 2.0, 1.0])
            if len(legacy_weights) < 3:
                legacy_weights = [4.0, 4.0, 2.0]
            windows_cfg = [
                {
                    "end_ms": float(cfg.get("dip_window_ms", [0.0, 90000.0])[1]),
                    "weight": float(legacy_weights[0]),
                    "norm_range": cfg.get("mse_norm_range", None)
                },
                {
                    "end_ms": float(cfg.get("recovery_window_ms", [120000.0, 210000.0])[1]),
                    "weight": float(legacy_weights[1]),
                    "norm_range": cfg.get("mse_norm_range", None)
                },
                {
                    "end_ms": -1,
                    "weight": float(legacy_weights[2]),
                    "norm_range": cfg.get("mse_norm_range", None)
                }
            ]

        if not windows_cfg:
            windows_cfg = [{"end_ms": -1, "weight": 1.0}]

        score = 0.0
        start_idx = 0

        for window in windows_cfg:
            if start_idx > (n - 1):
                break
            if not isinstance(window, dict):
                continue

            end_ms = window.get("end_ms", -1)
            if end_ms == -1:
                end_idx = n - 1
            else:
                end_idx = max(start_idx, min(n - 1, to_index(end_ms)))

            weight = float(window.get("weight", 1.0))
            norm_range = window.get("norm_range", None)
            score += weight * mse_window(start_idx, end_idx, norm_range)
            score += eval_window_features(start_idx, end_idx, window.get("features"))

            start_idx = end_idx + 1

        # If windows were under-specified (no trailing -1), continue with the last window settings.
        if start_idx <= (n - 1) and windows_cfg:
            last = windows_cfg[-1] if isinstance(windows_cfg[-1], dict) else {}
            weight = float(last.get("weight", 1.0))
            norm_range = last.get("norm_range", None)
            score += weight * mse_window(start_idx, n - 1, norm_range)
            score += eval_window_features(start_idx, n - 1, last.get("features"))

        # Extra (overlapping) feature-only evaluation windows. Each entry has
        # ``start_ms``, ``end_ms`` (-1 = end of trace) and ``features``. These
        # windows do NOT contribute MSE; they exist so shape/topology features
        # like ``dip_below_endpoints`` can span across MSE windows.
        extra_cfg = getattr(self.option, "extra_feature_windows", None)
        if isinstance(extra_cfg, list):
            for win in extra_cfg:
                if not isinstance(win, dict):
                    continue
                s_ms = win.get("start_ms", None)
                e_ms = win.get("end_ms", -1)
                s_idx = 0 if s_ms is None else max(0, min(n - 1, to_index(float(s_ms))))
                e_idx = (n - 1) if e_ms == -1 else max(s_idx, min(n - 1, to_index(float(e_ms))))
                score += eval_window_features(s_idx, e_idx, win.get("features"))

        # Ca onset penalty: penalize deviation from expected resting Ca level.
        # run.py always appends the pre-LTD Ca value (cas * 1e6 / 100, in nM/100 units)
        # as the LAST entry of the model trace. Read it unconditionally from mod_t[-1].
        # Configured via option.ca_onset_penalty = {"target": 0.7, "weight": ..., "tol": ...}.
        #
        # Two forms supported:
        #   - Pure quadratic (legacy, when ``tol`` absent or 0):
        #       pen = weight * (ln(ca/target))^2
        #   - Huber-on-log (when ``tol`` > 0): quadratic inside |ln(ca/target)|<=tol,
        #     linear beyond. This gives a strong, non-saturating pull when Ca is far
        #     off (drives the optimizer toward the correct order of magnitude) while
        #     vanishing smoothly near target so it does not dominate fine tuning.
        #       r = ln(ca/target) / tol
        #       pen = weight * r^2          if |r| <= 1
        #             weight * (2*|r| - 1)  otherwise
        ca_cfg = getattr(self.option, "ca_onset_penalty", None)
        if ca_cfg and isinstance(ca_cfg, dict) and len(mod_t) > 0:
            ca_val = float(mod_t[-1])
            ca_target = float(ca_cfg.get("target", 0.7))
            ca_weight = float(ca_cfg.get("weight", 0.0))
            ca_tol = float(ca_cfg.get("tol", 0.0))
            if ca_weight != 0 and ca_target > 0:
                if ca_val > 0:
                    log_ratio = log(ca_val / ca_target)
                    if ca_tol > 0:
                        r = abs(log_ratio) / ca_tol
                        if r <= 1.0:
                            score += ca_weight * r * r
                        else:
                            score += ca_weight * (2.0 * r - 1.0)
                    else:
                        score += ca_weight * log_ratio * log_ratio
                else:
                    # Non-positive Ca is unphysical; assign a large but finite penalty.
                    score += ca_weight * 100.0

        if self.option.output_level == "1":
            print("windowed fitness")
            print(score)

        return score


    def calc_spike(self, mod_t, exp_t, args):
        """
        Calculates the normalized absolute differences of the number of spikes in the traces.

        :param mod_t: the trace obtained from the model as ``list``
        :param exp_t: the input trace as ``list``
        :param args: optional arguments as ``dictionary``

        :return: the normalized absolute differences of the number of spikes, where the normalization is done
            by the sum of the number of spikes in both traces plus one

        """
        add_data = args.get("add_data", None)
        temp_fit = 0
        spikes = [[], []]

        if (self.model.spike_times == None):
            spikes[0] = self.detectSpike(mod_t)
        else:
            #only the number of spikes is needed (e.g the length of the timing vector)
            spikes[0] = self.model.spike_times
        #print spikes[0]
        if add_data != None:
            spikes[1] = add_data
        else:
            spikes[1] = self.detectSpike(exp_t)
        mod_spike = len(spikes[0])
        exp_spike = len(spikes[1])
        try:
            #temp_fit+=float(abs(mod_spike-exp_spike))/max( float(exp_spike),float(mod_spike-1) )
            temp_fit += float(abs(mod_spike - exp_spike)) / float(exp_spike + mod_spike + 1)
        except ZeroDivisionError:
            temp_fit += 1
        if self.option.output_level == "1":
            print("spike count")
            print("mod: ", mod_spike)
            print("exp: ", exp_spike)
            print(temp_fit)
        return temp_fit




    def get_efel_values(self, traces, feature):

        import warnings
        warnings.filterwarnings("ignore", category=RuntimeWarning)

        traces_results = efel.getFeatureValues(traces,[feature])

        warnings.filterwarnings("default", category=RuntimeWarning)
        return traces_results


    def FFun_for_Features(self, mod_t, features_data, feature, k, args={}):

        exp_mean = 0
        exp_std = 0
        # generating time trace for efel
        t_gen = frange(0, self.option.run_controll_tstop + self.option.run_controll_dt, self.option.run_controll_dt)
        t = []
        for n in t_gen:
            t.append(n)
        t = t[0:len(mod_t)]

        # converting list to numpy array for efel
        mod_t_np=np.array(mod_t)
        t_np=np.array(t)

        temp_fit=0
        trace = {}
        traces=[]
        trace['T'] = t_np
        trace['V'] = mod_t_np
        trace['stim_start'] = [self.option.stim_del]
        trace['stim_end'] = [self.option.stim_del + self.option.stim_dur]
        traces.append(trace)

        efel.setThreshold(self.thres)


        traces_results = self.get_efel_values(traces, feature)

        exp_mean = features_data[feature]["mean"][k]
        exp_std = features_data[feature]["std"][k]
        mod_result=traces_results[0][feature]

        if mod_result is not None and mod_result.size > 1 and (feature == 'AP_rise_time' or feature == 'AP_amplitude' or feature == 'AP_duration_half_width' or feature == 'AP_begin_voltage' or feature == 'AP_rise_rate'):
            mod_result = np.mean(mod_result[1:])
        elif mod_result is not None and mod_result.size > 1:
            mod_result = np.mean(mod_result)      #for features (AHP_depth, AP_duration_half_width) that gives a list as a result, the mean of the results is used
        elif mod_result is not None and mod_result.size!=0:                    # mod_result is a numpy array with one element, 0 element for AP1_amp or APlast_amp if no AP generated by the model
            mod_result=mod_result[0]

        if (mod_result == None or mod_result.size==0) and (exp_mean != None and exp_std != None):
            temp_fit=250
        elif exp_mean == None and exp_std == None :
            temp_fit=0

        else:
            result = abs(exp_mean - mod_result) / exp_std
            temp_fit = result

        return temp_fit


    def objective_fitness(self, candidates, args={}, delete_model=True):
        """
        Creates the weighted combination of fitness functions and calculates the combined fitness for every
        set of parameters created during the optimization proccess by seting the model parameters,
        running the simulation and evaluating the resulting trace. The selected fitness functions and the
        weights are determined from the ``option`` object.
        determined

        :param candidates: the candidates generated by the algorithm as a ``list`` of ``lists``
        :param args: optional arguments

        .. note::
            If additional information is loaded as well, then it's passed to the fitness functions along with
            the actual data traces.

        :return: the ``list`` of fitness values corresponding to the parameter sets

        """
        npcandidates=np.asarray(candidates).flatten()
        self.model_trace = []
        self.fitnes = []
        feature_score=[]
        features = self.option.feats
        weigths = self.option.weights
        if self.option.multi_objective:
                temp_fit=[]
        else:
        	temp_fit = 0
        if self.option.type[-1]!= 'features':
            window = int(self.option.spike_window)
        else:
            window=None
        if(self.option.simulator == 'Neuron'):
            "Instantiate a model class"
            self.model=modelHandler.modelHandlerNeuron(self.option.model_path,self.option.model_spec_dir,self.option.base_dir)
            self.model.hoc_obj.dt=self.option.GetModelRun()[1]
        else:
            self.model=modelHandler.externalHandler(self.option.GetSimParam()[1])
            self.model.SetNParams(self.option)

        try:
            s = self.option.GetUFunString()
            s = str.replace(s, "h.", "self.model.hoc_obj.")
            exec(compile(str.replace(s, "h(", "self.model.hoc_obj("), '<string>', 'exec'))
            self.usr_fun_name = self.option.GetUFunString().split("\n")[4][self.option.GetUFunString().split("\n")[4].find(" ") + 1:self.option.GetUFunString().split("\n")[4].find("(")]
            global usr_fun
            usr_fun = locals()[self.usr_fun_name]
        except SyntaxError:
            print("Your function contained syntax errors!! Please fix them!")
        except IndexError:
            pass

        section = self.option.GetObjTOOpt()
        

        if self.option.type[-1]!= 'features':
            k_range=self.reader.number_of_traces()
        else:
            k_range=len(self.reader.features_data["stim_amp"])


        if self.option.output_level == "1":
            print(npcandidates)
        l = self.ReNormalize(npcandidates)
        if(self.option.simulator == 'Neuron'):
            self.setParameters(section, l)
        self.model.CreateStimuli(self.option.GetModelStim())
        if self.option.output_level == "1":
            print(l)
        for k in range(k_range):     #for k in range(self.reader.number_of_traces()):
            try:
                add_data = [spike_frame(n - window, self.thres, n, 1, n + window, self.thres) for n in self.reader.additional_data.get(k)]
            except AttributeError:
                add_data = None
            args = {}
            args["add_data"] = add_data
            param = self.option.GetModelStimParam()
            parameter = param
            parameter[0] = param[0][k]
            if isinstance(parameter[0], str):
                self.model.SetCustStimuli(parameter)
            else:
                extra_param = self.option.GetModelRun()
                self.model.SetStimuli(parameter, extra_param)
            if self.option.multi_objective:
                if (not self.modelRunner(l,k)):
                    self.model_trace.append(self.model.record[0])
                    if self.option.output_level == "1":
                        print(features, weigths)
                    if (self.option.type[-1]!='features'):
                        for f, w in zip(features, weigths):
                            if abs(len(self.model.record[0])-len(self.reader.data.GetTrace(k)))>1:
                                raise sizeError("model: " + str(len(self.model.record[0])) + ", target: " + str(len(self.reader.data.GetTrace(k))))
                            temp_fit.append((f(self.model.record[0],
                                                              self.reader.data.GetTrace(k), args)))
                            feature_score.append((f(self.model.record[0],
                                                              self.reader.data.GetTrace(k), args))) 
                    else:
                        for f, w in zip(features, weigths):
                            temp_fit.append(self.FFun_for_Features(self.model.record[0],
                                                                self.reader.features_data, f, k, args))
                            feature_score.append(self.FFun_for_Features(self.model.record[0],
                                                                self.reader.features_data, f, k, args)) 
                else:
                        temp_fit.append(100)
            else:
                if (not self.modelRunner(l,k)):
                    self.model_trace.append(self.model.record[0])
                    if self.option.output_level == "1":
                        print(features, weigths)
                    if (self.option.type[-1]!='features'):
                        for f, w in zip(features, weigths):
                            if abs(len(self.model.record[0])-len(self.reader.data.GetTrace(k)))>1:
                                raise sizeError("model: " + str(len(self.model.record[0])) + ", target: " + str(len(self.reader.data.GetTrace(k))))
                            temp_fit += w * (f(self.model.record[0],
                                                            self.reader.data.GetTrace(k), args))
                            feature_score.append((f(self.model.record[0],
                                                              self.reader.data.GetTrace(k), args)))                                

                    else:
                        for f, w in zip(features, weigths):
                            temp_fit += w * self.FFun_for_Features(self.model.record[0],
                                                                self.reader.features_data, f, k, args)
                            feature_score.append(self.FFun_for_Features(self.model.record[0],
                                                                self.reader.features_data, f, k, args))    
                else:
                        temp_fit=100
        with open(self.option.base_dir+"/eval.txt", "a") as f: 
            f.write(str([temp_fit,[x for x in npcandidates]])+" \n")
        with open(self.option.base_dir+"/subfeature_scores.txt", "a") as f: 
            f.write(str([feature_score,[x for x in npcandidates]])+" \n")
        # Per-candidate full log (JSONL): nfe, score, normalized & real params,
        # model trace as the fitness saw it. Used for offline analysis to spot
        # promising candidates the optimizer dropped. Multi-process safe via
        # an exclusive flock on a sidecar counter file.
        if getattr(self.option, "log_candidates", True):
            try:
                import json as _json
                import os as _os
                import fcntl as _fcntl
                base = self.option.base_dir
                counter_path = base + "/candidate_log.counter"
                log_path = base + "/candidate_log.jsonl"
                header_path = base + "/candidate_log.header.json"

                trace = self.model_trace[0] if self.model_trace else []
                try:
                    trace_list = [float(x) for x in trace]
                except Exception:
                    trace_list = list(trace)

                params_norm = [float(x) for x in npcandidates]
                try:
                    params_real = [float(x) for x in l]
                except Exception:
                    params_real = params_norm
                rec = {
                    "score": (list(temp_fit) if isinstance(temp_fit, list) else float(temp_fit)),
                    "params_norm": params_norm,
                    "params_real": params_real,
                    "trace": trace_list,
                    "pid": _os.getpid(),
                }

                # Acquire counter lock, fetch+increment nfe, write header on
                # first call, append record, release lock.
                with open(counter_path, "a+") as cf:
                    _fcntl.flock(cf.fileno(), _fcntl.LOCK_EX)
                    cf.seek(0)
                    raw = cf.read().strip()
                    nfe = int(raw) if raw else 0
                    if nfe == 0 and not _os.path.exists(header_path):
                        try:
                            tstop, dt = self.option.GetModelRun()[0], self.option.GetModelRun()[1]
                            n_trace = len(trace_list)
                            n_v = max(0, n_trace - 1)
                            t_vec = [i * float(dt) for i in range(n_v)] if n_v > 1 else []
                            with open(header_path, "w") as hf:
                                _json.dump({
                                    "tstop": float(tstop),
                                    "dt": float(dt),
                                    "n_voltage_samples": n_v,
                                    "trace_layout": "voltage[0..n-2] + ca_nM_div100[n-1]",
                                    "time_ms": t_vec,
                                    "param_names": list(self.option.GetObjTOOpt()),
                                }, hf)
                        except Exception as _hdr_exc:
                            print("candidate_log header error:", _hdr_exc, flush=True)
                    rec["nfe"] = nfe
                    with open(log_path, "a") as lf:
                        lf.write(_json.dumps(rec, separators=(",", ":")) + "\n")
                    cf.seek(0); cf.truncate()
                    cf.write(str(nfe + 1))
                    cf.flush()
                    _fcntl.flock(cf.fileno(), _fcntl.LOCK_UN)
            except Exception as _log_exc:
                print("candidate_log error:", _log_exc, flush=True)
        if self.option.output_level == "1":
            print("current fitness: ",temp_fit)
        if(self.option.simulator == 'Neuron') and delete_model:
            #Deletes the reference of the instance
            del self.model
        ca_cfg = getattr(self.option, "ca_onset_penalty", None)
        if ca_cfg and isinstance(ca_cfg, dict):
            ca_nm = None
            if self.model_trace:
                mod_t = self.model_trace[0]
                try:
                    exp_t = self.reader.data.GetTrace(0)
                    print("Ca extraction: mod_t_len={0}, exp_t_len={1}, mod_t_last3={2}, exp_t_last3={3}, fit={4}".format(
                        len(mod_t), len(exp_t),
                        list(mod_t[-3:]) if len(mod_t) >= 3 else list(mod_t),
                        list(exp_t[-3:]) if len(exp_t) >= 3 else list(exp_t),
                        temp_fit), flush=True)
                    if len(mod_t) > 0:
                        # run.py always appends the Ca point as the last entry.
                        ca_nm = float(mod_t[-1]) * 100.0
                except Exception as _ca_exc:
                    print("Ca extraction error: mod_t_len={0}, exc={1}".format(
                        len(mod_t) if 'mod_t' in dir() else 'N/A', _ca_exc), flush=True)
            else:
                print("Ca extraction: model_trace empty", flush=True)
            return [temp_fit, ca_nm]
        return [temp_fit]

    def getErrorComponents(self, index_of_trace, model_output):
        """
        Creates the components of the fitness value for a pair of traces using the fitness functions
        and the weigths specified in the ``option`` object.

        :param index_of_trace: the index of the input trace (in case of multiple traces)
        :param model_output: the model trace as ``list``

        :return: a ``list`` containing the weight, the function instance, and the component's fitness value
            for every function instance i.e every component

        """

        features = self.option.feats
        weigths = self.option.weights
        fit_list = []
        window = self.option.spike_window
        try:
            add_data = [spike_frame(n - window, 0, n, 1, n + 50, 0) for n in self.reader.additional_data.get(index_of_trace)]
        except AttributeError:
            add_data = None
        args = {}
        args["add_data"] = add_data
        if self.option.type[-1]!='features' and self.option.type[-1]!='hippounit':
            for f, w in zip(features, weigths):
                fit_list.append([w, f, (f(model_output, self.reader.data.GetTrace(index_of_trace), args))])
        else:
            for f, w in zip(features, weigths):
                fit_list.append([w, f, self.FFun_for_Features(model_output,
                                                    self.reader.features_data, f, index_of_trace, args)])# index_of_trace is index of stim_amp here
        return fit_list

