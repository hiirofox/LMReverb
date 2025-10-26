#pragma once

#define _USE_MATH_DEFINES
#include <math.h>

template<int MaxDelayLen>
class DelayLine
{
private:
	//constexpr static int MaxDelayLen = 5000 + 120;
	float buf[MaxDelayLen];
	int pos = 0;

public:
	DelayLine()
	{
		memset(buf, 0, sizeof(buf));
	}
	void Reset()
	{
		memset(buf, 0, sizeof(buf));
		pos = 0;
	}
	int GetMaxDelay()
	{
		return MaxDelayLen;
	}
	inline void WriteSample(float in, int delay)
	{
		buf[(pos + delay) % MaxDelayLen] = in;
		pos = (pos + 1) % MaxDelayLen; // 循环缓冲区  
	}
	inline float ReadSample()
	{
		return buf[pos];
	}
};
template<int MaxDelayLen>
class DelayAPF
{
private:
	//constexpr static int MaxDelayLen = 5000 + 120;
	float buf[MaxDelayLen];
	int pos = 0;
	float out = 0;
public:
	DelayAPF()
	{
		memset(buf, 0, sizeof(buf));
	}
	void Reset()
	{
		memset(buf, 0, sizeof(buf));
		pos = 0;
	}
	int GetMaxDelay()
	{
		return MaxDelayLen;
	}
	inline void WriteSample(float in, float a, int delay)
	{
		out = buf[pos];
		in += out * a; // APF feedback
		out -= in * a; // APF output
		buf[(pos + delay) % MaxDelayLen] = in;
		pos = (pos + 1) % MaxDelayLen; // 循环缓冲区  
	}
	inline float ReadSample()
	{
		return out;
	}
};

class ReverbSVF
{
private:
	float f, q_inv;
	float hp = 0, bp = 0, lp = 0;
public:
	ReverbSVF()
	{
		f = 0.0f;
	}
	void SetFilterParam(float ctof)
	{
		f = ctof;
		q_inv = 1.0 / 0.707;
	}

	inline void ProcessIn(float in)
	{
		hp = in - q_inv * bp - lp;
		bp += hp * f;
		lp += bp * f;
	}
	inline float GetLP() const { return lp; }
	inline float GetHP() const { return hp; }
};

class ReverbAPF
{
private:
	constexpr static int MaxAPFNum = 1;
	float z1[MaxAPFNum] = { 0 };
	float z2[MaxAPFNum] = { 0 };
public:
	void Reset()
	{
		for (int i = 0; i < MaxAPFNum; ++i)
		{
			z1[i] = 0;
			z2[i] = 0;
		}
	}
	inline float Process(float in, float a)
	{
		for (int i = 0; i < MaxAPFNum; ++i)
		{
			in += z2[i] * a;
			float out = z2[i] - in * a;
			z2[i] = z1[i];
			z1[i] = in;
			in = out;
		}
		return in;
	}
};

class LatticeReverb
{
private:
	constexpr static int NumStages = 12; // Number of stages in the lattice filter
	constexpr static int MaxReverbDelay = 5120; // Maximum delay length for the reverb
	constexpr static int MaxPreDelay = 48000; // Maximum pre-delay length

	DelayAPF<MaxReverbDelay> delayLines[NumStages]; // Delay lines for each stage
	DelayLine<MaxPreDelay> predelayl, predelayr; // Pre-delay lines for left and right channels

	ReverbSVF lpfbl, lpfbr;
	ReverbSVF lpoutl, lpoutr;
	ReverbAPF apfs[NumStages];

	float feedback, room, diffusion, cross, dry, wet;
	int preDelay = 1;
	int delaytimes[NumStages]; // Delay times for each stage, can be set externally

	void UpdataRoom()
	{
		srand(27182818);
		//srand(31415926);
		for (int i = 0; i < NumStages / 2; i++)
		{
			float randv = (float)((rand() * rand()) % 100000) / 100000.0;
			//float randv = (float)i / (NumStages / 2);
			//float v = 1.0 * 0.45 + randv * 0.55;
			float v = 1.0 * 0.6 + randv * 0.4;
			//float v = 1.0 * 0.5 + randv * 0.5;
			//float v = 1.0 * 0.3 + randv * 0.7;

			v = v * room * MaxReverbDelay;
			delaytimes[i] = v;
			delaytimes[i + NumStages / 2] = v * 0.999;
		}
		for (int i = 0; i < NumStages; i++)
		{
			delayLines[i].Reset();
		}
	}
	float toStates[NumStages] = { 0.0f };
	inline float LatticeTo(float to, int i)
	{
		float out = delayLines[i].ReadSample();
		return toStates[i] = to - out * diffusion;
	}
	inline float LatticeFrom(float& from, int i)
	{
		float out = delayLines[i].ReadSample();
		delayLines[i].WriteSample(from * feedback, modv[i], delaytimes[i]);
		return out + toStates[i] * diffusion;
	}

	float fbvl = 0, fbvr = 0;
	int tapL1 = NumStages * 1 / 4;
	int tapR1 = NumStages * 3 / 4;

	float modv[NumStages] = { 0 }, modt[NumStages] = { 0 };
	float modRateVector[NumStages] = { 0.0f }; // Modulation vector for each stage
	float modrate = 1.0 / 48000.0, moddeep = 0.5;

	constexpr static int CostableSize = 2048;
	float costable[CostableSize] = { 0 };
public:
	LatticeReverb()
		: feedback(0), room(0.5), diffusion(0), dry(0.5f), wet(0.5f)
	{
		UpdataRoom();
		for (int i = 0; i < NumStages; i++)
		{
			float v = (float)((rand() * rand()) % 10000) / 10000.0 * (rand() % 2 ? 1 : -1);
			modRateVector[i] = 0.5 + v * 0.5;
		}

		for (int i = 0; i < NumStages; i++)
		{
			delayLines[i].Reset();
		}

		for (int i = 0; i < CostableSize; i++)
		{
			costable[i] = cosf((float)i / CostableSize * 2.0 * M_PI);
		}
	}
	void SetFeedback(float feedback)
	{
		this->feedback = expf((feedback - 1.0) * 0.125);
	}
	void SetLowPass(float lpfb, float lpout)
	{
		lpfb = lpfb * lpfb * 0.80;
		lpout = lpout * lpout * 0.99;
		lpfbl.SetFilterParam(lpfb);
		lpfbr.SetFilterParam(lpfb);
		lpoutl.SetFilterParam(lpout);
		lpoutr.SetFilterParam(lpout);
	}
	void SetDry(float dry) { this->dry = dry; }
	void SetWet(float wet) { this->wet = wet; }
	void SetCross(float cross) { this->cross = (1.0 - cross) * 0.5; }
	void SetDiffusion(float diffusion) { this->diffusion = (diffusion * 0.9 + 0.1) * 0.5; }
	void SetRoom(float room)
	{
		room = (500.0 + room * 4500.0) / 5000.0;
		if (this->room != room)
		{
			this->room = room;
			UpdataRoom();
		}
	}
	void SetPreDelay(float preDelay)
	{
		preDelay = (expf((preDelay - 1.0) * 4.0) - expf(-4.0)) / (1.0 - expf(-4.0));
		preDelay *= predelayl.GetMaxDelay() - 1;
		preDelay += 1;
		if (this->preDelay != (int)preDelay)
		{
			this->preDelay = (int)preDelay;
			predelayl.Reset();
			predelayr.Reset();
		}
	}
	void SetModRateDeep(float modrate, float moddeep)
	{
		this->modrate = modrate * modrate * 10.0 / 48000.0;
		this->moddeep = moddeep * 0.99;
	}
	void ProcessBlock(const float* inl, const float* inr, float* outl, float* outr, int numSamples)
	{
		for (int i = 0; i < numSamples; ++i)
		{
			float vl = inl[i], vr = inr[i];

			//float newfbl = fbvl * cross + fbvr * (1.0 - cross) + vl;
			//float newfbr = fbvr * cross + fbvl * (1.0 - cross) + vr;
			float newfbl = fbvr + vl;
			float newfbr = fbvl + vr;

			//float outlv = fbvl * wet;
			//float outrv = fbvr * wet;
			float outlv = toStates[tapL1] * wet;
			float outrv = toStates[tapR1] * wet;
			predelayl.WriteSample(outlv, preDelay);//pre delay
			predelayr.WriteSample(outrv, preDelay);
			outlv = predelayl.ReadSample();
			outrv = predelayr.ReadSample();
			lpoutl.ProcessIn(outlv);
			lpoutr.ProcessIn(outrv);
			outlv = lpoutl.GetLP();
			outrv = lpoutr.GetLP();
			float outlv2 = outrv * cross + outlv * (1.0 - cross);
			float outrv2 = outlv * cross + outrv * (1.0 - cross);
			outl[i] = vl * dry + outlv2;
			outr[i] = vr * dry + outrv2;

			lpfbl.ProcessIn(newfbl);
			lpfbr.ProcessIn(newfbr);
			fbvl = lpfbl.GetLP();
			fbvr = lpfbr.GetLP();

			for (int j = 0; j < NumStages; j++)
			{
				modv[j] = costable[(int)(modt[j] * (CostableSize - 1))] * moddeep;
				modt[j] += modrate * modRateVector[j];
				modt[j] -= (int)modt[j];
			}

			for (int j = 0; j < NumStages / 2; j++)
			{
				fbvl = LatticeTo(fbvl, j);
			}
			for (int j = NumStages / 2 - 1; j >= 0; j--)
			{
				//fbvl = apfs[j].Process(fbvl, modv[j]);
				fbvl = LatticeFrom(fbvl, j);
			}
			for (int j = NumStages / 2; j < NumStages; j++)
			{
				fbvr = LatticeTo(fbvr, j);
			}
			for (int j = NumStages - 1; j >= NumStages / 2; j--)
			{
				//fbvr = apfs[j].Process(fbvr, modv[j]);
				fbvr = LatticeFrom(fbvr, j);
			}

		}
	}
};